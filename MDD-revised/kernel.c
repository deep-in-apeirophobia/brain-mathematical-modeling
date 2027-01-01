// Fixed-step Euler-Maruyama. The supplied Gaussian increments can be summed
// over substeps for a pathwise coupled comparison of time steps.
#include <math.h>
#include <stddef.h>

void integrate(int trials, int bins, int steps, int substeps, double dt,
               const double *par, const double *W, const double *V,
               const double *stim, const double *init, const double *z,
               double *out, double *final) {
    const double *P=par, *C=par+8, *sd=par+16, *D=par+24;
    const double gain=par[32], tau=par[33], scale=sqrt(dt/(.001*substeps));
    for (int n=0; n<trials; ++n) {
        double E[8], I[8], dE[8], dI[8], a=init[17*n+16];
        for (int j=0;j<8;++j) {
            E[j]=init[17*n+j];
            I[j]=init[17*n+j+8];
        }
        for (int b=0;b<bins;++b) {
            double *row=out+9*(n*bins+b);
            for (int k=0;k<steps;++k) {
                const double *u=stim+8*(b*steps+k);
                double excess=fmax(0.,fmax(E[0],E[1])-.05);
                for (int j=0;j<8;++j) {
                    double e=C[j]*E[j]-D[j]*I[j]+P[j]+u[j]-(j<2?gain*a:0.);
                    double i=8*E[j]-3*I[j];
                    for (int l=0;l<8;++l) {
                        e+=W[8*j+l]*E[l];
                        i+=V[8*j+l]*E[l];
                    }
                    dE[j]=(dt/.010)*(-E[j]+(1-E[j])/(1+exp(-1.3*(e-4.))));
                    dI[j]=(dt/.020)*(-I[j]+(1-I[j])/(1+exp(-2.*(i-3.7))));
                }
                if (z) {
                    for (int r=0;r<substeps;++r)
                        for (int j=0;j<8;++j) dE[j]+=scale*sd[j]*(*z++);
                }
                for (int j=0;j<8;++j) {
                    E[j]=fmin(1.,fmax(0.,E[j]+dE[j]));
                    I[j]=fmin(1.,fmax(0.,I[j]+dI[j]));
                    row[j]+=E[j];
                }
                a+=dt/tau*(excess-a);
                row[8]+=a;
            }
            for (int j=0;j<9;++j) row[j]/=steps;
        }
        for (int j=0;j<8;++j) {
            final[17*n+j]=E[j];
            final[17*n+8+j]=I[j];
        }
        final[17*n+16]=a;
    }
}
