using System;
using System.IO;
using System.Linq;
using System.Globalization;
using System.Threading.Tasks;

class HybridAudit {
    static readonly System.Collections.Concurrent.ConcurrentBag<string> flagged =
        new System.Collections.Concurrent.ConcurrentBag<string>();
    static string Evaluate(string name, Series series, int seed) {
        const int count=2048;
        var random=new Random(seed);
        var prefix=new PrefixMoments(series);
        var tiled=new TiledIndex(series);
        var fits=new[]{new BoundaryFit(series,1e-8),new BoundaryFit(series,.01),new BoundaryFit(series,10)};
        int[] cutoffs={128,512,2048,8192};
        var errors=new double[cutoffs.Length,count];
        var used=new int[cutoffs.Length];
        var failures=new int[cutoffs.Length];
        var qr=new double[count];
        int zeroCount=0;
        double zeroAbs=0,fieldScaled=0;
        for(int j=0;j<count;j++) {
            int k=(int)Math.Exp(random.NextDouble()*Math.Log(8193));
            if(j%4==0)k=8192;
            int lo=random.Next(2,series.N-k-1),hi=lo+k-1;
            Cubic p=fits[j%fits.Length].Bridge(lo,hi);
            double direct=p.Direct(series,lo,hi), fast=prefix.Score(p,lo,hi);
            double discrepancy=Math.Abs(tiled.Score(p,lo,hi)-direct);
            fieldScaled=Math.Max(fieldScaled,discrepancy/Math.Max(1,direct));
            if(direct==0){zeroCount++;zeroAbs=Math.Max(zeroAbs,discrepancy);}
            double scale=direct==0?1:direct;
            qr[j]=discrepancy/scale;
            if(name.EndsWith("_test") && (qr[j]>1e-6 || direct==0)){
                var values=new[]{p.A,p.B,p.C,p.D,p.Origin,p.InvSpan,direct,tiled.Score(p,lo,hi)};
                flagged.Add(String.Join(",",name,j,lo,hi,String.Join(",",values.Select(v=>v.ToString("R")))));
            }
            for(int h=0;h<cutoffs.Length;h++) {
                if(k<cutoffs[h])continue;
                used[h]++;
                errors[h,j]=Math.Abs(fast-direct)/scale;
                if(errors[h,j]>1e-6) failures[h]++;
            }
        }
        string[] rows=new string[cutoffs.Length];
        for(int h=0;h<cutoffs.Length;h++) {
            var e=Enumerable.Range(0,count).Select(j=>errors[h,j]).ToArray();
            rows[h]=String.Join(",",name,cutoffs[h],count,used[h],failures[h],e.Max().ToString("R"),
                qr.Count(value=>value>1e-6),qr.Max().ToString("R"),zeroCount,zeroAbs.ToString("R"),fieldScaled.ToString("R"));
        }
        return String.Join("\n",rows);
    }
    public static void Main() {
        CultureInfo.DefaultThreadCurrentCulture=CultureInfo.InvariantCulture;
        var paths=Directory.GetFiles("inputs","*_test.tsv").OrderBy(p=>p,StringComparer.Ordinal).ToArray();
        if(paths.Length!=72)throw new InvalidDataException("Expected 72 station-channel series");
        var rows=new string[paths.Length+2];
        Parallel.For(0,paths.Length,i=>rows[i]=Evaluate(Path.GetFileNameWithoutExtension(paths[i]),Series.Read(paths[i]),4801+i));
        int n=16384;
        var t=Enumerable.Range(0,n).Select(i=>i+.17*Math.Sin(i)).ToArray();
        foreach(int j in new[]{0,1}) {
            double noise=j==0?1e-6:1e-10;
            var rng=new Random(565);
            var y=t.Select(x=>1-2*x/n+noise*(2*rng.NextDouble()-1)).ToArray();
            rows[paths.Length+j]=Evaluate("affine_noise_"+noise.ToString("G"),new Series(t,y,t.Select(x=>1.0).ToArray()),887);
        }
        File.WriteAllText("results/hybrid_audit.csv","series,cutoff,queries,prefix_calls,hybrid_fail,hybrid_max,qr_fail,qr_max,zero_count,qr_zero_abs,qr_unit_scaled_max\n"+String.Join("\n",rows)+"\n");
        File.WriteAllLines("results/small_scores.csv",new[]{"series,query,lo,hi,a,b,c,d,origin,invspan,direct,tiled"}.Concat(flagged.OrderBy(v=>v,StringComparer.Ordinal)));
    }
}
