using System;

// Linear-space prefix baseline: global scaled time, centered response and Kahan sums.
public class PrefixMoments {
    readonly double[,] sums;
    readonly Series s;
    readonly double origin,span,center;
    public long Bytes {get{return (long)(s.N+1)*12*8;}}
    public PrefixMoments(Series data) {
        s=data;origin=s.T[0];span=s.T[s.N-1]-origin;
        double mean=0;
        for(int i=0;i<s.N;i++)mean+=(s.Y[i]-mean)/(i+1);
        center=mean;
        sums=new double[s.N+1,12];var corrections=new double[12];
        for(int i=0;i<s.N;i++) {
            double u=(s.T[i]-origin)/span,v=s.Y[i]-center,power=1;
            for(int k=0;k<7;k++) {
                Add(i,k,power,corrections);
                if(k<4)Add(i,7+k,v*power,corrections);power*=u;
            }
            Add(i,11,v*v,corrections);
        }
    }
    void Add(int i,int k,double val,double[] correction) {
        double y=val-correction[k],old=sums[i,k],next=old+y;
        correction[k]=(next-old)-y;sums[i+1,k]=next;
    }
    double M(int lo,int hi,int k){return sums[hi+1,k]-sums[lo,k];}
    public double Score(Cubic p,int lo,int hi) {
        double u=(origin-p.Origin)*p.InvSpan,v=span*p.InvSpan;
        double a=((p.D*u+p.C)*u+p.B)*u+(p.A-center);
        double b=v*((3*p.D*u+2*p.C)*u+p.B),c=v*v*(3*p.D*u+p.C),d=v*v*v*p.D;
        return a*a*M(lo,hi,0)+2*a*b*M(lo,hi,1)+(b*b+2*a*c)*M(lo,hi,2)+
            2*(a*d+b*c)*M(lo,hi,3)+(c*c+2*b*d)*M(lo,hi,4)+2*c*d*M(lo,hi,5)+
            d*d*M(lo,hi,6)-2*(a*M(lo,hi,7)+b*M(lo,hi,8)+c*M(lo,hi,9)+d*M(lo,hi,10))+M(lo,hi,11);
    }
}
