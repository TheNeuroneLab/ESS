using System;

// Linear-space variant: long intervals cross tiles and use at most four factors.
public class TiledIndex {
    readonly Series s;
    readonly int width,tiles;
    readonly bool gram;
    readonly Summary[] prefix,suffix;
    readonly Summary[][] upper;
    readonly int[] log;
    public long PackedBytes {get{return 120L*(2L*s.N+(long)upper.Length*tiles);}}
    public TiledIndex(Series series,bool useGram=false) {
        s=series;gram=useGram;
        int levels=0;
        while((1L<<levels)<s.N)levels++;
        width=Math.Max(2,levels);tiles=1+(s.N-1)/width;
        prefix=new Summary[s.N];suffix=new Summary[s.N];
        for(int i=0;i<tiles;i++) {
            Leaf(prefix,First(i),Last(i),1);
            Leaf(suffix,Last(i),First(i),-1);
        }
        int size=1,depth=0;
        while(size<tiles){size*=2;depth++;}
        log=new int[size];
        for(int i=2;i<size;i++)log[i]=1+log[i/2];
        upper=new Summary[depth][];
        for(int level=0;level<depth;level++) {
            int half=1<<level;var layer=new Summary[tiles];upper[level]=layer;
            for(int start=0;start+half<tiles;start+=2*half) {
                Macro(layer,start+half-1,start,-1);
                Macro(layer,start+half,Math.Min(tiles-1,start+2*half-1),1);
            }
        }
    }
    int First(int i){return i*width;}
    int Last(int i){return Math.Min(s.N,(i+1)*width)-1;}
    void Leaf(Summary[] dst,int anchor,int end,int step) {
        var r=new Summary();double prev=0;
        for(int i=anchor;;i+=step) {
            double span=s.T[i]-s.T[anchor];
            r.Extend(span==0?1:prev/span,span==0?0:1,s.Y[i]-s.Y[anchor],gram);
            dst[i]=r;prev=span;
            if(i==end)break;
        }
    }
    void Macro(Summary[] dst,int start,int end,int step) {
        int anchor=step>0?First(start):Last(start);
        // First tile already has an appropriately oriented factor.
        var r=step>0?prefix[Last(start)]:suffix[First(start)];
        dst[start]=r;
        double previous=s.T[step>0?Last(start):First(start)]-s.T[anchor];
        for(int j=start;j!=end;) {
            j+=step;
            int left=First(j),right=Last(j);
            double span=s.T[step>0?right:left]-s.T[anchor];
            double shrink=previous/span,alpha=(s.T[left]-s.T[anchor])/span,
                beta=(s.T[right]-s.T[left])/span,shift=s.Y[left]-s.Y[anchor];
            if(gram)r.AddTileGram(prefix[right],shrink,alpha,beta,shift);
            else r.AddTile(prefix[right],shrink,alpha,beta,shift);
            dst[j]=r;previous=span;
        }
    }
    double Part(Summary r,Cubic p,int anchor,int end) {
        return r.Score(p,s.T[anchor],s.T[end]-s.T[anchor],s.Y[anchor],gram);
    }
    public double Score(Cubic p,int lo,int hi) {
        int i=lo/width,j=hi/width;
        if(i==j)return p.Direct(s,lo,hi);
        double total=Part(suffix[lo],p,Last(i),lo)+Part(prefix[hi],p,First(j),hi);
        int l=i+1,r=j-1;
        if(l>r)return total;
        if(l==r)return total+Part(prefix[Last(l)],p,First(l),Last(l));
        int level=log[l^r],mid=((l>>(level+1))<<(level+1))+(1<<level);
        return total+Part(upper[level][l],p,Last(mid-1),First(l))+
            Part(upper[level][r],p,First(mid),Last(r));
    }
}
