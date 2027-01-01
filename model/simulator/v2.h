/* Analytic ZYX transformations for the V2 pilot. Inputs are measured
   Euler angles and their first derivatives. Matrices use zero indexing. */
static double bounded(double x, double ref){
    return clip(x,0.25*ref,2.0*ref);
}
static void v2(int id,const double *g,double *s,const double *q,
    const double *dq,const double *ddq,const double *y,const double *dy,
    const double *dprev,const Par *p,double *tau){
    double a=dy[1],b=dy[2],c=dy[3],sp=sin(y[1]),cp=cos(y[1]),st=sin(y[2]),ct=cos(y[2]);
    double cc=fmax(cp*ct,0.2), W[3][3]={{1,0,-st},{0,cp,sp*ct},{0,-sp,cp*ct}};
    double D[3][3]={{0,0,-ct*b},{0,-sp*a,cp*a*ct-sp*st*b},{0,-cp*a,-sp*a*ct-cp*st*b}};
    double w[3]={a-st*c,cp*b+sp*ct*c,-sp*b+cp*ct*c};
    double e[4],de[4],u[4],sb[4],nn=0;
    int i,j;
    for(i=0;i<4;i++){e[i]=q[i]-y[i];de[i]=dq[i]-dy[i];}
    if(id==9 || id==10){ /* SMC-S / SMC-M */
        for(i=0;i<4;i++){
            double sl=de[i]+g[i]*e[i];
            sb[i]=id==9?sl/g[8+i]:g[4+i]*sl; nn+=sb[i]*sb[i];
        }
        nn=sqrt(nn);
        /* shape=0 rational unit vector, 1 tanh, 2 radial saturation */
        double sliding_scale=(p->shape==0 || p->shape==3)?1/(1+nn):(p->shape==1?(nn>1e-10?tanh(nn)/nn:1):1/fmax(1,nn));
        for(i=0;i<4;i++){
            double v=sb[i], z=id==9?fabs(v):nn;
            if(z>p->diag[2+i]) p->diag[2+i]=z;
            if(z>1) p->diag[6+i]+=1;
            double sig=p->shape==1?tanh(v):(p->shape==2?v/(1+fabs(v)):clip(v,-1,1));
            u[i]=ddq[i]+g[i]*de[i]+(id==9?g[4+i]*sig:g[8]*sliding_scale*v/g[4+i]);
        }
        tau[0]=(p->m*(u[0]+p->g)+p->kfd*dy[0])/cc;
        for(i=0;i<3;i++){
            int k=(i+1)%3,l=(i+2)%3;
            if(id==9 || (id==10 && p->shape==3))tau[i+1]=p->J[i]*u[i+1]+p->kfa*dy[i+1];
            else {
                double r=0;
                for(j=0;j<3;j++)r+=W[i][j]*u[j+1]+D[i][j]*dy[j+1];
                tau[i+1]=p->J[i]*r+(p->J[l]-p->J[k])*w[k]*w[l]+p->kfa*w[i];
            }
        }
        return;
    }
    /* ABS-S and ABS-M share the altitude law. s holds masses and drags.
       Componentwise projection is a numerical safeguard in this pilot. */
    for(i=0;i<(id==7?4:1);i++){
        double z1=-e[i],z2=-de[i]+g[i]*z1,nu=ddq[i]+g[i]*de[i]+(i==0?p->g:0);
        double M=i==0?p->m:p->J[i-1],d=i==0?p->kfd:p->kfa;
        tau[i]=(-z1-g[4+i]*z2+s[i]*nu+s[4+i]*dy[i])/(i==0?cc:1);
        double v=p->Ts*g[8+i]*z2;
        s[i]=bounded(s[i]-v*nu,M); s[4+i]=bounded(s[4+i]-v*dy[i],d);
    }
    if(id==7)return;
    double Y[3][4]={{0}}, z[3],v[3]={-e[1],-cp*e[2]-sp*(st*e[1]+e[3])/ct,
                                       sp*e[2]-cp*(st*e[1]+e[3])/ct};
    for(i=0;i<3;i++){
        int k=(i+1)%3,l=(i+2)%3;
        z[i]=w[i]; Y[i][3]=w[i]; Y[i][l]=w[k]*w[l]; Y[i][k]=-w[k]*w[l];
        for(j=0;j<3;j++){
            double des=dq[j+1]+g[j+1]*e[j+1];
            z[i]-=W[i][j]*des;
            Y[i][i]+=D[i][j]*des+W[i][j]*(ddq[j+1]+g[j+1]*de[j+1]);
        }
        tau[i+1]=-v[i]-g[5+i]*z[i];
        for(j=0;j<4;j++)tau[i+1]+=Y[i][j]*s[j==3?5:j+1];
    }
    for(j=0;j<4;j++){
        double grad=0; int k=j==3?5:j+1;
        for(i=0;i<3;i++)grad+=Y[i][j]*z[i];
        s[k]=bounded(s[k]-p->Ts*g[9+j]*grad,j==3?p->kfa:p->J[j]);
    }
}
