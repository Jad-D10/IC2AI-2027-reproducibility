"""Compile the supplied MEX math loop as a plain C shared library. No MATLAB API."""
from pathlib import Path
import subprocess, os
s=Path("inputs/hexa_sim_mex.c").read_text()
s=s.replace('#include "mex.h"', '#include <stddef.h>')
i=s.index("void mexFunction")
j=s.index("    p.m = pp[0]")
s=s[:i]+'''void flight(const double *pp, const double *A,const double *Ab,const double *Ai,
 int al,const double *G,int id,const double *vec,const double *r,const double *m,
 const double *J,const double *eff,const double *dtau,const double *fw,const double *noise,
 int N,int Nn,double *L,double *info,int exact,int shape,double init){
    int nh=50,k,i,j;
    double x[14], s[12], q[4], dq[4], ddq[4], dprev[4], ex[4];
    double kw[6] = {0}; int stw[6]={-1,-1,-1,-1,-1,-1};
    double queue[6][MAXDELAY]; Par p;
    p.exact=exact; p.shape=shape; p.diag=info;
''' + s[j:]
s=s[:s.index('    plhs[0]')]+s[s.index('    info[0]'):]
s=s.replace('mexErrMsgTxt("hexa_sim_mex: bad delay.");','return;').replace('mxIsFinite','isfinite').replace('mxGetNaN()','NAN')
s=s.replace('int delay;', 'int delay,exact,shape; double *diag;')
s=s.replace('    for (k = 0; k < N; k++) {','''    if (id==2) for(i=0;i<12;i++) s[i]*=init;
    for (k = 0; k < N; k++) {''')
s=s.replace('acc[i] = ddq[i] + g[i]*de[i] + g[4+i]*clip(sl/g[8+i], -1, 1);','''double v=sl/g[8+i];
            if(fabs(v)>p->diag[2+i]) p->diag[2+i]=fabs(v);
            if(fabs(v)>1) p->diag[6+i]+=1;
            double sig=p->shape==1?tanh(v):(p->shape==2?v/(1+fabs(v)):clip(v,-1,1));
            acc[i] = ddq[i] + g[i]*de[i] + g[4+i]*sig;''')
s=s.replace('nn = sqrt(nn);','nn = sqrt(nn); if(nn>p->diag[2])p->diag[2]=nn;')
# Use eta and Euler rates as states. Transform to body frame and back within each RK stage.
i=s.index('    for (j = 0; j < 6; j++) dx[8+j]')
s=s[:i]+'''    if(p->exact){
        double a=x[5], b=x[6], c=x[7], sp=sin(x[1]),cp=cos(x[1]),st=sin(x[2]),ct=cos(x[2]);
        double u=a-st*c, v=cp*b+sp*ct*c, w=-sp*b+cp*ct*c;
        /* r = Omega_dot - W_dot*eta_dot */
        double r1=((J[1]-J[2])*v*w+tau[1]-p->kfa*u)/J[0]+ct*b*c;
        double r2=((J[2]-J[0])*u*w+tau[2]-p->kfa*v)/J[1]+sp*a*b-(cp*a*ct-sp*st*b)*c;
        double r3=((J[0]-J[1])*u*v+tau[3]-p->kfa*w)/J[2]+cp*a*b+(sp*a*ct+cp*st*b)*c;
        dx[7]=(sp*r2+cp*r3)/ct;
        dx[5]=r1+st*dx[7]; dx[6]=cp*r2-sp*r3;
    }
''' +s[i:]
s=s.replace('static void controller(', '#include "v2.h"\nstatic void controller(')
s=s.replace('    if (id == 1) {','    if(id>=7){v2(id,g,s,q,dq,ddq,y,dy,dprev,p,tau);return;}\n    if (id == 1) {')
s=s.replace('    if (id==2) for','''    if(id==7 || id==8) {
        s[0]=p.m*init; s[4]=p.kfd*init;
        for(i=0;i<3;i++){s[i+1]=p.J[i]*init;s[i+5]=p.kfa*init;}
    }
    if (id==2) for''')
s=s.replace('info[0] = 1; info[1] = k*p.Ts;', 'info[0] = 1; info[1] = k*p.Ts; info[10]=x[1];info[11]=x[2];info[12]=x[0]-q[0];')
# Ideal virtual input, skipping allocation, lag and motor faults. Keep additive disturbances.
s=s.replace('    double tau[4];\n    int i, j;', '    double tau[4];\n    int i, j;')
s=s.replace('    for (i = 0; i < 4; i++) dx[i]', '    if(p->ideal) for(i=0;i<4;i++)tau[i]=dt[i]+p->request[i];\n    for (i = 0; i < 4; i++) dx[i]')
s=s.replace('double *diag;', 'double *diag; int ideal; double request[4];')
s=s.replace('p.exact=exact;', 'p.ideal=(al==4);p.exact=exact;')
s=s.replace('        for (j = 0; j < 6; j++) {\n            kp[j]', '        if(p.ideal){for(i=0;i<4;i++) p.request[i]=tau[i];}\n        for (j = 0; j < 6; j++) {\n            kp[j]')
s=s.replace('        for (j = 0; j < 6; j++) wc[j] = sqrt', '        if(p.ideal)for(i=0;i<4;i++)dprev[i]=0;\n        for (j = 0; j < 6; j++) wc[j] = sqrt')

s=s.replace("        controller(id, vec,", "        if(id==7 || id==8) for(i=0;i<8;i++) L[k+N*(30+i)]=s[i];\n        controller(id, vec,")
s=s.replace("L[k + N*i] = x[i];","L[k + N*(38+i)] = x[4+i]; L[k + N*i] = x[i];")
assert "38+i" in s
Path('flight.c').write_text(s)
subprocess.run([os.environ.get('CC','gcc'),'-O3','-std=c99','-fPIC','-shared','-ffp-contract=off','flight.c','-lm','-o','flight.so'],check=True)
