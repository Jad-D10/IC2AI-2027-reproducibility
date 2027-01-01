/* HEXA_SIM_MEX  Compiled copy of the loop in simulate_hexa.m.
 *
 * It repeats the MATLAB files controller_step.m, allocate.m, boxqp.m and
 * hexa_dynamics.m line by line. tests/run_tests.m checks that both versions
 * give the same trajectories. Compile with compile_mex.m.
 *
 * [L, info] = hexa_sim_mex(P, A, Abar, Apinv, alloc_id, G, ctrl_id, vec,
 *                          r, m, J, eff, dtau, fw, noise, nh)
 */
#include "mex.h"
#include <math.h>
#include <string.h>

typedef struct {
    double m, g, J[3], kfd, kfa, kmax, taum, Ts, wr[4], dtol[4], whov;
    int delay;
} Par;

#define MAXDELAY 64

static double clip(double v, double lo, double hi)
{
    return v < lo ? lo : (v > hi ? hi : v);
}

/* ------------------------------------------------------------------------ */
/* min 0.5 x'Gx - h'x over 0<=x<=1 ; st: -1 lower, 0 free, 1 upper           */
static int boxqp(const double *G, const double *h, double *x, int *st)
{
    const double TOL = 1e-10;
    int iter = 0, last = -1, pass, i, j, k;
    for (pass = 0; pass < 50; pass++) {
        for (;;) {
            int F[6], nf = 0, bad = 0;
            double M[36], z[6], a[6], amin = 1.0;
            for (i = 0; i < 6; i++) if (st[i] == 0) F[nf++] = i;
            if (!nf) break;
            for (i = 0; i < nf; i++) {
                double s = h[F[i]];
                for (k = 0; k < 6; k++) if (st[k] != 0) s -= G[F[i] + 6*k]*x[k];
                z[i] = s;
                for (j = 0; j < nf; j++) M[i + 6*j] = G[F[i] + 6*F[j]];
            }
            /* Cholesky solve */
            for (j = 0; j < nf; j++) {
                double s = M[j + 6*j];
                for (k = 0; k < j; k++) s -= M[j + 6*k]*M[j + 6*k];
                M[j + 6*j] = sqrt(s > 1e-300 ? s : 1e-300);
                for (i = j + 1; i < nf; i++) {
                    s = M[i + 6*j];
                    for (k = 0; k < j; k++) s -= M[i + 6*k]*M[j + 6*k];
                    M[i + 6*j] = s/M[j + 6*j];
                }
            }
            for (i = 0; i < nf; i++) {
                for (k = 0; k < i; k++) z[i] -= M[i + 6*k]*z[k];
                z[i] /= M[i + 6*i];
            }
            for (i = nf - 1; i >= 0; i--) {
                for (k = i + 1; k < nf; k++) z[i] -= M[k + 6*i]*z[k];
                z[i] /= M[i + 6*i];
            }
            iter++;
            for (i = 0; i < nf; i++) {
                double xi = x[F[i]];
                a[i] = 1.0;
                if (z[i] < 0)      { a[i] = xi/(xi - z[i]);         bad = 1; }
                else if (z[i] > 1) { a[i] = (1 - xi)/(z[i] - xi);   bad = 1; }
                if (a[i] < amin) amin = a[i];
            }
            if (!bad) {
                for (i = 0; i < nf; i++) x[F[i]] = z[i];
                break;
            }
            for (i = 0; i < nf; i++) {
                int q = F[i];
                double xi = x[q];
                x[q] = xi + amin*(z[i] - xi);
                if (a[i] <= amin + 1e-14) {
                    if (z[i] < 0)      { st[q] = -1; x[q] = 0; }
                    else if (z[i] > 1) { st[q] =  1; x[q] = 1; }
                }
            }
        }
        {
            double vmax = -1.0;
            int jm = 0;
            for (i = 0; i < 6; i++) {
                double w = h[i], v = 0.0;
                for (k = 0; k < 6; k++) w -= G[i + 6*k]*x[k];
                if (st[i] == -1) v = w;
                else if (st[i] == 1) v = -w;
                if (i == last && st[i] != 0) v = 0.0;
                if (i == 0 || v > vmax) { vmax = v; jm = i; }
            }
            if (vmax <= TOL) return iter;
            st[jm] = 0;
            last = jm;
        }
    }
    return iter;
}

/* ------------------------------------------------------------------------ */
static void inverse_dynamics(const double *acc, const double *dy, double cc,
                             const Par *p, double *tau)
{
    const double *J = p->J;
    tau[0] = (p->m*(acc[0] + p->g) + p->kfd*dy[0])/cc;
    tau[1] = J[0]*acc[1] - (J[1] - J[2])*dy[2]*dy[3] + p->kfa*dy[1];
    tau[2] = J[1]*acc[2] - (J[2] - J[0])*dy[1]*dy[3] + p->kfa*dy[2];
    tau[3] = J[2]*acc[3] - (J[0] - J[1])*dy[1]*dy[2] + p->kfa*dy[3];
}

static double keep(double e, double d, double tol)
{
    return (fabs(d) > tol && e*d < 0) ? 0.0 : 1.0;
}

/* ------------------------------------------------------------------------ */
static void controller(int id, const double *g, double *s, const double *q,
                       const double *dq, const double *ddq, const double *y,
                       const double *dy, const double *dprev, const Par *p,
                       double *tau)
{
    double e[4], de[4], cc, M[4], D[4];
    int i, j;
    for (i = 0; i < 4; i++) { e[i] = q[i] - y[i]; de[i] = dq[i] - dy[i]; }
    cc = cos(y[1])*cos(y[2]);
    if (cc < 0.2) cc = 0.2;
    M[0] = p->m; D[0] = p->kfd;
    for (i = 1; i < 4; i++) { M[i] = p->J[i-1]; D[i] = p->kfa; }

    if (id == 1) {                                             /* PID        */
        for (i = 0; i < 4; i++)
            tau[i] = M[i]*ddq[i] + D[i]*dq[i]
                   + g[i]*e[i] + g[4+i]*s[i] + g[8+i]*de[i];
        tau[0] = (tau[0] + p->m*p->g)/cc;
        for (i = 0; i < 4; i++) s[i] += p->Ts*e[i]*keep(e[i], dprev[i], p->dtol[i]);
    } else if (id == 4 || id == 5) {                           /* LQID, LQIF */
        double xa[12], K[48];
        const double *J = p->J;
        for (i = 0; i < 4; i++) { xa[i] = s[i]; xa[4+i] = e[i]; xa[8+i] = de[i]; }
        for (i = 0; i < 48; i++) {
            K[i] = g[i];
            if (id == 5)
                K[i] = K[i] + dq[1]*g[48+i] + dq[2]*g[96+i] + dq[3]*g[144+i];
        }
        for (i = 0; i < 4; i++) {
            double v = 0;
            for (j = 0; j < 12; j++) v += K[i + 4*j]*xa[j];
            tau[i] = M[i]*ddq[i] + D[i]*dq[i];
            if (id == 5) {
                if (i == 1) tau[i] -= (J[1] - J[2])*dq[2]*dq[3];
                if (i == 2) tau[i] -= (J[2] - J[0])*dq[1]*dq[3];
                if (i == 3) tau[i] -= (J[0] - J[1])*dq[1]*dq[2];
            }
            tau[i] += v;
        }
        tau[0] = (tau[0] + p->m*p->g)/cc;
        for (i = 0; i < 4; i++) s[i] += p->Ts*e[i]*keep(e[i], dprev[i], p->dtol[i]);
    } else if (id == 2) {                                      /* ABS        */
        double z1[4], z2[4], acc[4], gyr[4];
        gyr[0] = 0; gyr[1] = dy[2]*dy[3]; gyr[2] = dy[1]*dy[3]; gyr[3] = dy[1]*dy[2];
        for (i = 0; i < 4; i++) {
            double c1 = g[i], c2 = g[4+i];
            z1[i] = -e[i];
            z2[i] = -de[i] + c1*z1[i];
            acc[i] = ddq[i] - c1*(z2[i] - c1*z1[i]);
            if (i == 0) acc[i] += p->g;
            tau[i] = -z1[i] - c2*z2[i] - s[i]*gyr[i] - s[4+i]*dy[i] + s[8+i]*acc[i];
        }
        tau[0] /= cc;
        for (i = 0; i < 4; i++) {
            double ga = g[8+i], go = keep(-z2[i], dprev[i], p->dtol[i]);
            s[i]   += p->Ts*go*ga*gyr[i]*z2[i];
            s[4+i] += p->Ts*go*ga*dy[i]*z2[i];
            s[8+i] -= p->Ts*go*ga*acc[i]*z2[i];
        }
    } else if (id == 3) {                                      /* SMC        */
        double acc[4];
        for (i = 0; i < 4; i++) {
            double sl = de[i] + g[i]*e[i];
            acc[i] = ddq[i] + g[i]*de[i] + g[4+i]*clip(sl/g[8+i], -1, 1);
        }
        inverse_dynamics(acc, dy, cc, p, tau);
    } else {                                                   /* USMC       */
        double acc[4], sb[4], nn = 0, rho = g[8];
        for (i = 0; i < 4; i++) {
            sb[i] = g[4+i]*(de[i] + g[i]*e[i]);
            nn += sb[i]*sb[i];
        }
        nn = sqrt(nn);
        for (i = 0; i < 4; i++)
            acc[i] = ddq[i] + g[i]*de[i] + rho*(sb[i]/(nn + 1))/g[4+i];
        inverse_dynamics(acc, dy, cc, p, tau);
    }
}

/* ------------------------------------------------------------------------ */
static void dynamics(const double *x, const double *wc, const Par *p,
                     const double *A, double m, const double *J,
                     const double *eff, const double *dt, double fw, double *dx)
{
    double tau[4];
    int i, j;
    for (i = 0; i < 4; i++) {
        tau[i] = dt[i];
        for (j = 0; j < 6; j++) tau[i] += A[i + 4*j]*eff[j]*x[8+j]*x[8+j];
    }
    for (i = 0; i < 4; i++) dx[i] = x[4+i];
    dx[4] = (cos(x[1])*cos(x[2])*tau[0] - p->kfd*x[4] + fw)/m - p->g;
    dx[5] = (x[6]*x[7]*(J[1] - J[2]) + tau[1] - p->kfa*x[5])/J[0];
    dx[6] = (x[5]*x[7]*(J[2] - J[0]) + tau[2] - p->kfa*x[6])/J[1];
    dx[7] = (x[5]*x[6]*(J[0] - J[1]) + tau[3] - p->kfa*x[7])/J[2];
    for (j = 0; j < 6; j++) dx[8+j] = (wc[j] - x[8+j])/p->taum;
}

/* ------------------------------------------------------------------------ */
void mexFunction(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[])
{
    const double *pp, *A, *Ab, *Ai, *G, *vec, *r, *m, *J, *eff, *dtau, *fw, *noise;
    double *L, *info, x[14], s[12], q[4], dq[4], ddq[4], dprev[4], ex[4];
    double kw[6] = {0, 0, 0, 0, 0, 0};            /* warm start of CLSW       */
    int stw[6] = {-1, -1, -1, -1, -1, -1};
    double queue[6][MAXDELAY];                    /* rotor commands on their way */
    int al, id, nh, N, Nn, k, i, j;
    Par p;

    if (nrhs != 16) mexErrMsgTxt("hexa_sim_mex: 16 inputs expected.");
    pp = mxGetPr(prhs[0]);  A = mxGetPr(prhs[1]);  Ab = mxGetPr(prhs[2]);
    Ai = mxGetPr(prhs[3]);  al = (int)mxGetScalar(prhs[4]);  G = mxGetPr(prhs[5]);
    id = (int)mxGetScalar(prhs[6]);  vec = mxGetPr(prhs[7]);
    r = mxGetPr(prhs[8]);   m = mxGetPr(prhs[9]);  J = mxGetPr(prhs[10]);
    eff = mxGetPr(prhs[11]); dtau = mxGetPr(prhs[12]); fw = mxGetPr(prhs[13]);
    noise = mxGetPr(prhs[14]); nh = (int)mxGetScalar(prhs[15]);
    N  = (int)mxGetM(prhs[8]);
    Nn = (int)mxGetM(prhs[14]);

    p.m = pp[0]; p.g = pp[1]; for (i = 0; i < 3; i++) p.J[i] = pp[2+i];
    p.kfd = pp[5]; p.kfa = pp[6]; p.kmax = pp[7]; p.taum = pp[8]; p.Ts = pp[9];
    for (i = 0; i < 4; i++) { p.wr[i] = pp[10+i]; p.dtol[i] = pp[14+i]; }
    p.whov = pp[18];
    p.delay = (int)pp[19];
    if (p.delay < 0 || p.delay >= MAXDELAY) mexErrMsgTxt("hexa_sim_mex: bad delay.");
    for (j = 0; j < 6; j++) for (i = 0; i < MAXDELAY; i++) queue[j][i] = p.whov;

    plhs[0] = mxCreateDoubleMatrix(N, 30, mxREAL);
    L = mxGetPr(plhs[0]);
    plhs[1] = mxCreateDoubleMatrix(2, 1, mxREAL);
    info = mxGetPr(plhs[1]);
    info[0] = 0; info[1] = (N - 1)*p.Ts;

    memset(x, 0, sizeof x); memset(s, 0, sizeof s);
    memset(q, 0, sizeof q); memset(dq, 0, sizeof dq); memset(dprev, 0, sizeof dprev);
    for (j = 0; j < 6; j++) x[8+j] = p.whov;
    for (i = 0; i < 4; i++) ex[i] = exp(-p.wr[i]*p.Ts);
    if (id == 2) {
        s[1] = p.J[1] - p.J[2]; s[2] = p.J[2] - p.J[0]; s[3] = p.J[0] - p.J[1];
        s[4] = -p.kfd; s[5] = s[6] = s[7] = -p.kfa;
        s[8] = p.m; for (i = 0; i < 3; i++) s[9+i] = p.J[i];
    }

    for (k = 0; k < N; k++) {
        double y[4], dy[4], tau[4], kp[6], kb[6], wc[6], h = p.Ts;
        double Jk[3], ek[6], dt[4], k1[14], k2[14], k3[14], k4[14], xx[14];
        int in = k/nh, sat = 0, iter = 0, bad = 0;

        for (i = 0; i < 4; i++) {
            ddq[i] = p.wr[i]*p.wr[i]*(r[k + N*i] - q[i]) - 2*p.wr[i]*dq[i];
            y[i]  = x[i]   + noise[in + Nn*i];
            dy[i] = x[4+i] + noise[in + Nn*(4+i)];
        }
        controller(id, vec, s, q, dq, ddq, y, dy, dprev, &p, tau);

        for (j = 0; j < 6; j++) {
            kp[j] = 0;
            for (i = 0; i < 4; i++) kp[j] += Ai[j + 6*i]*tau[i];
            if (kp[j] < 0 || kp[j] > 1) sat = 1;
            kb[j] = clip(kp[j], 0, 1);
        }
        if (al == 1 || al == 3 || (al == 2 && sat)) {
            double hh[6];
            int st[6];
            for (i = 0; i < 6; i++) {
                hh[i] = 0;
                for (j = 0; j < 6; j++) hh[i] += G[i + 6*j]*kp[j];
                if (al == 1) { kb[i] = 0; st[i] = -1; }
                else if (al == 3) { kb[i] = kw[i]; st[i] = stw[i]; }
                else st[i] = kp[i] <= 0 ? -1 : (kp[i] >= 1 ? 1 : 0);
            }
            iter = boxqp(G, hh, kb, st);
            if (al == 3) for (i = 0; i < 6; i++) { kw[i] = kb[i]; stw[i] = st[i]; }
        }
        for (i = 0; i < 4; i++) {
            dprev[i] = -tau[i];
            for (j = 0; j < 6; j++) dprev[i] += Ab[i + 4*j]*kb[j];
        }
        for (j = 0; j < 6; j++) wc[j] = sqrt(p.kmax*kb[j]);

        for (i = 0; i < 4; i++) {
            L[k + N*i] = x[i];            L[k + N*(4+i)]  = q[i];
            L[k + N*(8+i)] = tau[i];      L[k + N*(12+i)] = dprev[i];
        }
        for (j = 0; j < 6; j++) { L[k + N*(16+j)] = x[8+j]; L[k + N*(22+j)] = wc[j]; }
        L[k + N*28] = sat;  L[k + N*29] = iter;

        for (i = 0; i < 14; i++) if (!mxIsFinite(x[i])) bad = 1;
        if (bad || fabs(x[1]) > 1.4 || fabs(x[2]) > 1.4 || fabs(x[0] - q[0]) > 10) {
            double nanv = mxGetNaN();
            info[0] = 1; info[1] = k*p.Ts;
            for (i = k + 1; i < N; i++) for (j = 0; j < 30; j++) L[i + N*j] = nanv;
            return;
        }

        for (j = 0; j < 6; j++) {                 /* extra delay of the command */
            queue[j][k % MAXDELAY] = wc[j];
            if (p.delay > 0) wc[j] = queue[j][(k - p.delay + MAXDELAY) % MAXDELAY];
        }
        for (i = 0; i < 3; i++) Jk[i] = J[k + N*i];
        for (i = 0; i < 6; i++) ek[i] = eff[k + N*i];
        for (i = 0; i < 4; i++) dt[i] = dtau[k + N*i];
        dynamics(x, wc, &p, A, m[k], Jk, ek, dt, fw[k], k1);
        for (i = 0; i < 14; i++) xx[i] = x[i] + h/2*k1[i];
        dynamics(xx, wc, &p, A, m[k], Jk, ek, dt, fw[k], k2);
        for (i = 0; i < 14; i++) xx[i] = x[i] + h/2*k2[i];
        dynamics(xx, wc, &p, A, m[k], Jk, ek, dt, fw[k], k3);
        for (i = 0; i < 14; i++) xx[i] = x[i] + h*k3[i];
        dynamics(xx, wc, &p, A, m[k], Jk, ek, dt, fw[k], k4);
        for (i = 0; i < 14; i++) x[i] += h/6*(k1[i] + 2*k2[i] + 2*k3[i] + k4[i]);

        for (i = 0; i < 4; i++) {
            double e0 = q[i] - r[k + N*i], c0 = dq[i] + p.wr[i]*e0;
            q[i]  = r[k + N*i] + (e0 + c0*h)*ex[i];
            dq[i] = (dq[i] - p.wr[i]*c0*h)*ex[i];
        }
    }
}
