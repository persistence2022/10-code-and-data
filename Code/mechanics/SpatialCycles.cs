using System;
using System.Threading.Tasks;

namespace TowerAudit {
public static class SpatialCycles {
    public static double[,] Count(double[] X, int n, int workers) {
        int cols = X.Length/n;
        double[,] y = new double[cols,2];
        Parallel.For(0,cols,new ParallelOptions {MaxDegreeOfParallelism=workers}, j => {
            double[] st = new double[n];
            int start = j*n, end = start+n, h=0;
            double last = X[start], trend = 0, c3 = 0, c5 = 0;
            st[h++]=last;
            for (int i=start+1;i<=end;i++) {
                if (i<end) {
                    double step=X[i]-last;
                    if (step==0) continue;
                    if (trend*step>=0) {last=X[i]; trend=step; continue;}
                    trend=step;
                }
                st[h++]=last;
                while (h>=3) {
                    double r=Math.Abs(st[h-2]-st[h-3]);
                    if (Math.Abs(st[h-1]-st[h-2])<r) break;
                    double r3=r*r*r;
                    if (h==3) {
                        st[0]=st[1];st[1]=st[2];h--;r3*=0.5;
                    } else {
                        st[h-3]=st[h-1];h-=2;
                    }
                    c3+=r3;c5+=r3*r*r;
                }
                if (i<end) last=X[i];
            }
            for (int i=1;i<h;i++) {
                double r=Math.Abs(st[i]-st[i-1]),r3=0.5*r*r*r;
                c3+=r3;c5+=r3*r*r;
            }
            y[j,0]=c3;y[j,1]=c5;
        });
        return y;
    }
}
}
