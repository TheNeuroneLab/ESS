using System;
using System.IO;
using System.Diagnostics;
using System.Globalization;

class Scaling {
    static string F(double x) {return x.ToString("R",CultureInfo.InvariantCulture);}
    static void RunSize(StreamWriter file,int size,int rep) {
        var rng=new Random(991);var t=new double[size];var y=new double[size];var r=new double[size];
        double time=0;
        for(int i=0;i<size;i++) {
            time+=rng.NextDouble()<.02?9:1;t[i]=time;
            y[i]=Math.Sin(.005*time)+.15*Math.Cos(.091*time)+.1*rng.NextDouble();r[i]=1;
        }
        var s=new Series(t,y,r);var sw=Stopwatch.StartNew();
        var fit=new BoundaryFit(s,.01);sw.Stop();double filter=sw.Elapsed.TotalSeconds;
        const int count=65536;
        var left=new int[count];var right=new int[count];
        for(int j=0;j<count;j++) {
            int width=rng.Next(256,2049);left[j]=rng.Next(2,size-width-1);right[j]=left[j]+width-1;
        }
        sw.Restart();var index=new TiledIndex(s);sw.Stop();double build=sw.Elapsed.TotalSeconds;
        double direct=0,tiled=0,worst=0;
        sw.Restart();
        for(int j=0;j<count;j++) {
            var p=fit.Bridge(left[j],right[j]);tiled+=index.Score(p,left[j],right[j]);
        }
        sw.Stop();double elapsed=sw.Elapsed.TotalSeconds;
        sw.Restart();
        for(int j=0;j<count;j++) {
            var p=fit.Bridge(left[j],right[j]);direct+=p.Direct(s,left[j],right[j]);
        }
        sw.Stop();double scan=sw.Elapsed.TotalSeconds;
        for(int j=0;j<count;j+=17) {
            var p=fit.Bridge(left[j],right[j]);double refScore=p.Direct(s,left[j],right[j]);
            worst=Math.Max(worst,Math.Abs(index.Score(p,left[j],right[j])-refScore)/Math.Max(1,refScore));
        }
        file.WriteLine(String.Join(",",rep,size,count,F(filter),F(build),index.PackedBytes,F(elapsed),
            F(scan),F(tiled),F(direct),F(worst)));
    }
    public static void Run() {
        using(var file=File.CreateText("results/scaling.csv")) {
            file.WriteLine("repeat,n,queries,filter,build,packed_bytes,tiled_seconds,direct_seconds,tiled_sse,direct_sse,worst_sample_error");
            foreach(int n in new int[]{4096,16384,65536,262144,1048576}) {
                for(int rep=0;rep<3;rep++) {
                    GC.Collect();GC.WaitForPendingFinalizers();RunSize(file,n,rep);file.Flush();
                }
            }
        }
    }
}
