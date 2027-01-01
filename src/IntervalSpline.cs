using System;
using System.IO;
using System.Linq;
using System.Globalization;

// Position and oriented velocity, followed by the three covariance entries.
public struct State {
    public double X,V,P,C,S;
    public State(double x,double v,double p,double c,double s) {
        X=x; V=v; P=p; C=c; S=s;
    }
}

public class Series {
    public readonly double[] T,Y,R;
    public int N { get { return T.Length; } }
    public Series(double[] t,double[] y,double[] r) {
        if(t.Length!=y.Length || r.Length!=t.Length || t.Length<5)
            throw new ArgumentException("Expect at least five observations");
        for(int i=0;i<t.Length;i++) {
            if((i>0 && t[i]<=t[i-1]) || !(r[i]>0) ||
               !Finite(t[i]) || !Finite(y[i]) || !Finite(r[i]))
                throw new ArgumentException("Invalid time, response or variance");
        }
        T=t; Y=y; R=r;
    }
    static bool Finite(double x) {return !Double.IsNaN(x) && !Double.IsInfinity(x);}
    public static Series Read(string path) {
        var rows=File.ReadAllLines(path).Select(line=>line.Split('\t')).ToArray();
        return new Series(rows.Select(f=>double.Parse(f[0],CultureInfo.InvariantCulture)).ToArray(),
            rows.Select(f=>double.Parse(f[1],CultureInfo.InvariantCulture)).ToArray(),
            rows.Select(f=>f.Length>2?double.Parse(f[2],CultureInfo.InvariantCulture):1.0).ToArray());
    }
}

// Coefficients in the bridge coordinate u=(t-origin)*invSpan.
public struct Cubic {
    public double A,B,C,D,Origin,InvSpan;
    public double Value(double u) {return ((D*u+C)*u+B)*u+A;}
    public double Direct(Series data,int lo,int hi) {
        double sum=0;
        for(int i=lo;i<=hi;i++) {
            double error=Value((data.T[i]-Origin)*InvSpan)-data.Y[i];
            sum+=error*error;
        }
        return sum;
    }
    // Same local coordinates as the factors: anchor time, anchor response and signed span.
    public double Centered(Series data,int lo,int hi) {
        double t0=data.T[lo],y0=data.Y[lo],span=data.T[hi]-t0;
        double u=(t0-Origin)*InvSpan,v=span*InvSpan;
        double x=((D*u+C)*u+B)*u+(A-y0),y=v*((3*D*u+2*C)*u+B),z=v*v*(3*D*u+C),w=v*v*v*D;
        double inv=lo==hi?0:1/span,sum=0;
        for(int i=lo;i<=hi;i++) {
            double s=(data.T[i]-t0)*inv,error=(((w*s+z)*s+y)*s+x)-(data.Y[i]-y0);
            sum+=error*error;
        }
        return sum;
    }
    public static Cubic Line(Series data,int lo,int hi) {
        int l=lo-1,r=hi+1;
        return new Cubic {A=data.Y[l],B=data.Y[r]-data.Y[l],Origin=data.T[l],
            InvSpan=1/(data.T[r]-data.T[l])};
    }
}

public class BoundaryFit {
    readonly Series data;
    readonly State[] left,right;
    readonly double q;
    public BoundaryFit(Series s,double varianceRatio) {
        // Zero gives the weighted affine fit to the exterior data.
        if(!(varianceRatio>=0) || Double.IsInfinity(varianceRatio)) throw new ArgumentOutOfRangeException("varianceRatio");
        data=s; q=varianceRatio; left=Filter(0,1); right=Filter(s.N-1,-1);
    }
    State[] Filter(int start,int dir) {
        State[] states=new State[data.N];
        int i=start+dir;
        double h=Math.Abs(data.T[i]-data.T[start]),r=data.R[i];
        var z=new State(data.Y[i],(data.Y[i]-data.Y[start])/h,r,r/h,
            (r+data.R[start])/(h*h)+q*h/3);
        states[i]=z;
        for(i+=dir;i>=0 && i<data.N;i+=dir) {
            h=Math.Abs(data.T[i]-data.T[i-dir]); r=data.R[i];
            double d=z.P+h*(2*z.C+h*z.S)+q*h*h*h/3;
            double c=z.C+h*z.S+q*h*h/2, v=z.S+q*h;
            double predicted=z.X+h*z.V, error=data.Y[i]-predicted, den=d+r;
            z=new State(predicted+d/den*error,z.V+c/den*error,
                r*(d/den),r*(c/den),v-c*(c/den));
            states[i]=z;
        }
        return states;
    }
    public Cubic Bridge(int lo,int hi) {
        if(lo<2 || hi<lo || hi>data.N-3) throw new ArgumentOutOfRangeException("interval");
        int l=lo-1,r=hi+1;
        State a=left[l],b=right[r];
        double h=data.T[r]-data.T[l], c=b.C*(-1), v=-b.V;
        double s00=a.P+h*(2*a.C+h*a.S)+q*h*h*h/3+b.P;
        double s01=a.C+h*a.S+q*h*h/2+c, s11=a.S+q*h+b.S;
        double d0=(b.X-a.X)-h*a.V,d1=v-a.V;
        // Cholesky elimination of the two-by-two innovation matrix.
        double ratio=s01/s00, pivot=s11-ratio*s01;
        if(!(pivot>0)) throw new ArithmeticException("Nonpositive innovation pivot");
        double z1=(d1-ratio*d0)/pivot,z0=(d0-s01*z1)/s00;
        double dl=(a.P+h*a.C)*z0+a.C*z1, dr=-(b.P*z0+c*z1);
        double delta=(b.X-a.X)+(dr-dl);
        double vl=h*(a.V+(a.C+h*a.S)*z0+a.S*z1);
        double vr=h*(v-c*z0-b.S*z1);
        return new Cubic {A=a.X+dl,B=vl,C=3*delta-2*vl-vr,D=vl+vr-2*delta,
            Origin=data.T[l],InvSpan=1/h};
    }
}

// Packed upper triangle. For QR it stores R, for moments the upper half of A'A.
public struct Summary {
    double a,b,c,d,e,f,g,h,i,j,k,l,m,n,o;
    static double Sq(double x) {return x*x;}
    static void Rotate(ref double old,ref double incoming,double cs,double sn) {
        double tmp=cs*old+sn*incoming;
        incoming=cs*incoming-sn*old; old=tmp;
    }
    static void Pivot(ref double diag,double x,out double cs,out double sn) {
        // Scaled hypot avoids squaring a large input before normalization.
        double scale=Math.Max(Math.Abs(diag),Math.Abs(x));
        if(scale==0) {cs=1;sn=0;return;}
        double norm=scale*Math.Sqrt(Sq(diag/scale)+Sq(x/scale));
        cs=diag/norm;sn=x/norm;diag=norm;
    }
    public void Extend(double shrink,double endpoint,double centered,bool gram) {
        // Reparameterize old rows, then append [1,u,u^2,u^3,y-y0].
        double s2=shrink*shrink,s3=s2*shrink;
        double x=1,y=endpoint,z=y*y,w=z*y,v=centered;
        if(gram) {
            a+=1; b=b*shrink+y; c=c*s2+z; d=d*s3+w; e+=v;
            f=f*s2+y*y;g=g*s3+y*z;h=h*s2*s2+y*w;i=i*shrink+y*v;
            j=j*s2*s2+z*z;k=k*s2*s3+z*w;l=l*s2+z*v;
            m=m*s3*s3+w*w;n=n*s3+w*v;o+=v*v;
            return;
        }
        b*=shrink; f*=shrink; c*=s2;g*=s2;j*=s2;d*=s3;h*=s3;k*=s3;m*=s3;
        Append(x,y,z,w,v);
    }
    void Append(double x,double y,double z,double w,double v) {
        double cs,sn;
        Pivot(ref a,x,out cs,out sn);
        Rotate(ref b,ref y,cs,sn);Rotate(ref c,ref z,cs,sn);
        Rotate(ref d,ref w,cs,sn);Rotate(ref e,ref v,cs,sn);
        Pivot(ref f,y,out cs,out sn);Rotate(ref g,ref z,cs,sn);
        Rotate(ref h,ref w,cs,sn);Rotate(ref i,ref v,cs,sn);
        Pivot(ref j,z,out cs,out sn);Rotate(ref k,ref w,cs,sn);Rotate(ref l,ref v,cs,sn);
        Pivot(ref m,w,out cs,out sn);Rotate(ref n,ref v,cs,sn);
        Pivot(ref o,v,out cs,out sn);
    }
    public void AddTile(Summary tile,double shrink,double alpha,double beta,double shift) {
        // The old anchor is fixed as the accumulated span grows.
        double s2=shrink*shrink,s3=s2*shrink;
        b*=shrink;f*=shrink;c*=s2;g*=s2;j*=s2;d*=s3;h*=s3;k*=s3;m*=s3;
        // Apply the affine basis change to each row of the incoming R.
        AddTransformed(tile.a,tile.b,tile.c,tile.d,tile.e,alpha,beta,shift);
        AddTransformed(0,tile.f,tile.g,tile.h,tile.i,alpha,beta,shift);
        AddTransformed(0,0,tile.j,tile.k,tile.l,alpha,beta,shift);
        AddTransformed(0,0,0,tile.m,tile.n,alpha,beta,shift);
        AddTransformed(0,0,0,0,tile.o,alpha,beta,shift);
    }
    // Gram counterpart of AddTile on the same partition, G <- D G D + T'G_tile T.
    public void AddTileGram(Summary t,double shrink,double alpha,double beta,double shift) {
        double s2=shrink*shrink,s3=s2*shrink;
        b*=shrink;c*=s2;d*=s3;f*=s2;g*=s3;h*=s2*s2;i*=shrink;j*=s2*s2;k*=s2*s3;l*=s2;m*=s3*s3;n*=s3;
        double e0=t.e+shift*t.a,e1=t.i+shift*t.b,e2=t.l+shift*t.c,e3=t.n+shift*t.d;
        o+=t.o+shift*(2*t.e+shift*t.a);
        Lift(ref e0,ref e1,ref e2,ref e3,alpha,beta);e+=e0;i+=e1;l+=e2;n+=e3;
        double a0=t.a,a1=t.b,a2=t.c,a3=t.d,b0=t.b,b1=t.f,b2=t.g,b3=t.h;
        double c0=t.c,c1=t.g,c2=t.j,c3=t.k,d0=t.d,d1=t.h,d2=t.k,d3=t.m;
        Lift(ref a0,ref a1,ref a2,ref a3,alpha,beta);Lift(ref b0,ref b1,ref b2,ref b3,alpha,beta);
        Lift(ref c0,ref c1,ref c2,ref c3,alpha,beta);Lift(ref d0,ref d1,ref d2,ref d3,alpha,beta);
        Lift(ref a0,ref b0,ref c0,ref d0,alpha,beta);Lift(ref a1,ref b1,ref c1,ref d1,alpha,beta);
        Lift(ref a2,ref b2,ref c2,ref d2,alpha,beta);Lift(ref a3,ref b3,ref c3,ref d3,alpha,beta);
        a+=a0;b+=a1;c+=a2;d+=a3;f+=b1;g+=b2;h+=b3;j+=c2;k+=c3;m+=d3;
    }
    static void Lift(ref double x,ref double y,ref double z,ref double w,double p,double r) {
        double pp=p*p,rr=r*r;
        w=pp*p*x+3*pp*r*y+3*p*rr*z+rr*r*w;z=pp*x+2*p*r*y+rr*z;y=p*x+r*y;
    }
    void AddTransformed(double x,double y,double z,double w,double v,double a0,double b0,double shift) {
        double aa=a0*a0,bb=b0*b0;
        Append(x,a0*x+b0*y,aa*x+2*a0*b0*y+bb*z,
            aa*a0*x+3*aa*b0*y+3*a0*bb*z+bb*b0*w,v+shift*x);
    }
    public double Score(Cubic p,double baseTime,double span,double baseValue,bool gram) {
        double u=(baseTime-p.Origin)*p.InvSpan,v=span*p.InvSpan;
        double x=((p.D*u+p.C)*u+p.B)*u+(p.A-baseValue);
        double y=v*((3*p.D*u+2*p.C)*u+p.B);
        double z=v*v*(3*p.D*u+p.C),w=v*v*v*p.D;
        if(gram) return x*(a*x+2*(b*y+c*z+d*w-e))+y*(f*y+2*(g*z+h*w-i))
            +z*(j*z+2*(k*w-l))+w*(m*w-2*n)+o;
        return Sq(a*x+b*y+c*z+d*w-e)+Sq(f*y+g*z+h*w-i)+Sq(j*z+k*w-l)+Sq(m*w-n)+Sq(o);
    }
}

public class RangeIndex {
    readonly Series data;
    readonly bool gram;
    readonly Summary[][] levels;
    readonly int[] log;
    public long PackedBytes {get {return (long)levels.Length*data.N*120;}}
    public RangeIndex(Series s,bool useGram) {
        data=s;gram=useGram;
        int size=1,depth=0;
        while(size<s.N) {size*=2;depth++;}
        log=new int[size];
        for(int i=2;i<size;i++)log[i]=1+log[i/2];
        levels=new Summary[depth][];
        for(int level=0;level<depth;level++) {
            int half=1<<level;
            var layer=new Summary[s.N];levels[level]=layer;
            for(int start=0;start<s.N;start+=2*half) {
                int split=start+half;
                if(split>=s.N) break;
                BuildSide(layer,split-1,start,-1);
                BuildSide(layer,split,Math.Min(s.N-1,split+half-1),1);
            }
        }
    }
    void BuildSide(Summary[] layer,int anchor,int end,int dir) {
        var factor=new Summary();
        double previousSpan=0;
        for(int idx=anchor;;idx+=dir) {
            double span=data.T[idx]-data.T[anchor];
            factor.Extend(span==0?1:previousSpan/span,span==0?0:1,
                data.Y[idx]-data.Y[anchor],gram);
            layer[idx]=factor;previousSpan=span;
            if(idx==end)break;
        }
    }
    public double Score(Cubic p,int lo,int hi) {
        if(lo==hi)return p.Direct(data,lo,hi);
        int level=log[lo^hi],split=((lo>>(level+1))<<(level+1))+(1<<level);
        var layer=levels[level];
        return layer[lo].Score(p,data.T[split-1],data.T[lo]-data.T[split-1],data.Y[split-1],gram)
            +layer[hi].Score(p,data.T[split],data.T[hi]-data.T[split],data.Y[split],gram);
    }
}
