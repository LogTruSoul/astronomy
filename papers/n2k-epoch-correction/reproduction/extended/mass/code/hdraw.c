/* Single and joint Keplerian observables at a common set of dates.
 * Angular units mas, K m/s, times BJD-ish days. Input [P,e,Tp,w,K,c,O,Mstar,
 * Q,e2,phase2,w2,m2,c2,O2]. Planet masses MJ, host Msun. */
#include <math.h>
#define PI2 6.2831853071795864769
#define GM 1.3271244e20
#define RATIO (1.2668653e17/GM)
#define AU 149597870700.
static inline double axis(double P,double m){
    double b=P*86400./PI2;
    return cbrt(GM*m*b*b)/AU;
}
static inline void add(int n,int ns,const double *t,const double *S,const double *C,
                   double P,double e,double Tp,double w,double K,double ci,double O,double scale,
                   double *a,int both){
    double uw=cos(w),vw=sin(w),s=sqrt(1.-e*e),co=cos(O),so=sin(O);
    double ax=scale*(so*uw+co*ci*vw),ay=scale*(co*uw-so*ci*vw);
    double bx=scale*(-so*vw+co*ci*uw)*s,by=scale*(-co*vw-so*ci*uw)*s;
    for (int j=0;j<n;j++){
        double M=(t[j]-Tp)*PI2/P,E=M+.84*e*copysign(1.,sin(M)),c,d;
        for (int l=0;l<12;l++){
            c=cos(E);d=sin(E);
            double dx=(E-e*d-M)/(1.-e*c);
            if(fabs(dx)<1.e-12)break;
            E-=dx;
        }
        double value=j<ns?(S[j]*ax+C[j]*ay)*(c-e)+(S[j]*bx+C[j]*by)*d:
                   K*s*(uw*s*c-vw*d)/(1.-e*c);
        if(both)a[j]+=value;else a[j]=value;
    }
}
void draw(int count,int n,int ns,int dim,const double *t,const double *S,const double *C,
          const double *input,double *output,double *meta,int filter){
    for(int i=0;i<count;i++){
        const double *u=input+dim*i;double *a=output+n*i,*o=meta+4*i;
        double P=u[0],e=u[1],K=u[4],ci=u[5],ms=u[7],s=sqrt(1.-ci*ci);
        double x=K*sqrt(1.-e*e)/s*cbrt(P*86400./(PI2*GM));
        double m=x*cbrt(ms*ms);
        for(int k=0;k<9;k++)m=x*cbrt((ms+m)*(ms+m));
        o[0]=m/RATIO;o[1]=999.;o[2]=0.;o[3]=0.;
        if(!(o[0]<80.))continue;
        double r=axis(P,ms+m),A=r*m/(ms+m)*20.55,Tp2=0.,K2=0.,A2=0.;
        o[3]=A;
        if(dim==15){
            double Q=u[8],f=u[9],m2=u[12]*RATIO,mt=ms+m+m2,r2=axis(Q,mt);
            double rh=.5*(r+r2)*cbrt((m+m2)/(3.*ms));
            o[1]=(r2*(1.-f)-r*(1.+e))/rh;
            if(o[1]<2.)continue;
            Tp2=2457936.875-u[10]*Q/PI2;
            K2=PI2*r2*m2/mt*AU/(Q*86400.)*sqrt((1.-u[13]*u[13])/(1.-f*f));
            o[2]=K2;A2=r2*m2/mt*20.55;
        }
        if(filter)continue;
        add(n,ns,t,S,C,P,e,u[2],u[3],K,ci,u[6],A,a,0);
        if(dim==15)add(n,ns,t,S,C,u[8],u[9],Tp2,u[11],K2,u[13],u[14],A2,a,1);
    }
}
