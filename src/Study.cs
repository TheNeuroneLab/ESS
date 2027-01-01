using System;
using System.IO;
using System.Linq;
using System.Globalization;
using System.Diagnostics;
using System.Threading;
using System.Threading.Tasks;

class Study {
    static readonly int[] Widths={1,6,12,24,48,72,168,336,720};
    static string F(double x) {return x.ToString("R",CultureInfo.InvariantCulture);}
    struct Window {public int L,H; public Window(int l,int h){L=l;H=h;}}
    static Window[] Windows(Series s,int width,int hours) {
        var result=new System.Collections.Generic.List<Window>();
        int l=0,r=0;
        for(int start=0;start<=hours-width;start++) {
            while(l<s.N && s.T[l]<start)l++;
            while(r<s.N && s.T[r]<start+width)r++;
            if(l>=2 && r<=s.N-2 && r>l)result.Add(new Window(l,r-1));
        }
        return result.ToArray();
    }
    static void Census(string path,bool tiled,bool extended) {
        var s=Series.Read(path);
        string name=Path.GetFileNameWithoutExtension(path);
        int hours=name.EndsWith("_train")?17520:17544;
        var index=tiled?null:new RangeIndex(s,false);
        var compact=tiled?new TiledIndex(s):null;
        var sets=Widths.Select(w=>Windows(s,w,hours)).ToArray();
        using(var output=File.CreateText((extended?"results/extended/":tiled?"results/tiled/":"results/")+name+".csv")) {
            output.WriteLine("series,width,model,observations,placements,targets,sse");
            for(int model=extended?-16:-9;model<=(extended?-9:2);model++) {
                bool line=model==-9 && !extended;
                var fit=line?null:new BoundaryFit(s,Math.Pow(10,model));
                for(int k=0;k<Widths.Length;k++) {
                    double sum=0;long targets=0;
                    foreach(var win in sets[k]) {
                        var p=fit==null?Cubic.Line(s,win.L,win.H):fit.Bridge(win.L,win.H);
                        sum+=tiled?compact.Score(p,win.L,win.H):index.Score(p,win.L,win.H);targets+=win.H-win.L+1;
                    }
                    output.WriteLine(String.Join(",",name,Widths[k],line?"line":model.ToString(),
                        s.N,sets[k].Length,targets,F(sum)));
                }
            }
        }
    }
    public static void Sampling() {
        var paths=Directory.GetFiles("inputs","*_train.tsv").OrderBy(p=>p).ToArray();
        var records=new string[paths.Length];
        Parallel.For(0,paths.Length,idx=>{
            var s=Series.Read(paths[idx]);var windows=Windows(s,168,17520);var index=new TiledIndex(s);
            var fits=Enumerable.Range(-8,11).Select(k=>new BoundaryFit(s,Math.Pow(10,k))).ToArray();
            string name=Path.GetFileNameWithoutExtension(paths[idx]);
            var lines=new System.Collections.Generic.List<string>();var rng=new Random(767+idx);
            for(int rep=0;rep<200;rep++) {
                var sums=new double[fits.Length];
                for(int draw=1;draw<=128;draw++) {
                    var w=windows[rng.Next(windows.Length)];
                    for(int j=0;j<fits.Length;j++)sums[j]+=index.Score(fits[j].Bridge(w.L,w.H),w.L,w.H);
                    if(draw==1 || draw==8 || draw==32 || draw==128) {
                        int best=Array.IndexOf(sums,sums.Min())-8;
                        lines.Add(String.Join(",",name,rep,draw,best));
                    }
                }
            }
            records[idx]=String.Join("\n",lines);
        });
        File.WriteAllText("results/sampled_choices.csv","series,rep,draws,exponent\n"+String.Join("\n",records)+"\n");
    }
    static void Audit(string source,string requests,string output) {
        var s=Series.Read(source);
        var qr=new RangeIndex(s,false);var gram=new RangeIndex(s,true);var tiled=new TiledIndex(s);
        var lines=File.ReadAllLines(requests).Select(t=>t.Split(',')).GroupBy(f=>f[2]);
        using(var file=File.CreateText(output)) {
            file.WriteLine("lo,hi,q,qr,gram,tiled,direct,a,b,c,d,origin,invspan");
            foreach(var group in lines) {
                var fit=new BoundaryFit(s,double.Parse(group.Key,CultureInfo.InvariantCulture));
                foreach(var f in group) {
                    int l=int.Parse(f[0]),r=int.Parse(f[1]);var p=fit.Bridge(l,r);
                    file.WriteLine(String.Join(",",l,r,group.Key,F(qr.Score(p,l,r)),F(gram.Score(p,l,r)),
                        F(tiled.Score(p,l,r)),F(p.Direct(s,l,r)),F(p.A),F(p.B),F(p.C),F(p.D),F(p.Origin),F(p.InvSpan)));
                }
            }
        }
    }
    static void Precision() {
        const int size=16384;
        var t=Enumerable.Range(0,size).Select(i=>i+.17*Math.Sin(i)).ToArray();
        var noise=new Random(207);
        var residual=t.Select(i=>2*noise.NextDouble()-1).ToArray();
        using(var file=File.CreateText("results/precision.csv")) {
            file.WriteLine("amplitude,lo,hi,direct,qr,gram,tiled");
            foreach(double amp in new double[]{1e-2,1e-4,1e-6,1e-8,1e-10,1e-12}) {
                // The cubic is specified independently of the held-out values.
                var p=new Cubic {A=1,B=-2,C=.7,D=.8,Origin=0,InvSpan=1.0/size};
                var y=t.Select((v,i)=>p.Value(v*p.InvSpan)+amp*residual[i]).ToArray();
                var s=new Series(t,y,t.Select(i=>1.0).ToArray());
                var qr=new RangeIndex(s,false);var gram=new RangeIndex(s,true);var tiled=new TiledIndex(s);var rng=new Random(212);
                for(int j=0;j<1000;j++) {
                    int w=(int)Math.Exp(Math.Log(8)+rng.NextDouble()*Math.Log(8192.0/8));
                    int l=rng.Next(size-w);int h=l+w-1;
                    file.WriteLine(String.Join(",",F(amp),l,h,F(p.Direct(s,l,h)),F(qr.Score(p,l,h)),F(gram.Score(p,l,h)),F(tiled.Score(p,l,h))));
                }
            }
        }
    }
    static void Benchmark(string path,int count) {
        var s=Series.Read(path);var fit=new BoundaryFit(s,.01);var rng=new Random(535);
        // Warm the scoring and construction kernels before recording individual runs.
        var warm=new Series(s.T.Take(32).ToArray(),s.Y.Take(32).ToArray(),s.R.Take(32).ToArray());
        foreach(bool mode in new bool[]{true,false})
            new RangeIndex(warm,mode).Score(new BoundaryFit(warm,.01).Bridge(3,23),3,23);
        using(var diff=File.CreateText("results/field_numeric.csv"))
        using(var f=File.CreateText("results/timing.csv")) {
            diff.WriteLine("repeat,width,lo,hi,direct,qr,tiled,gram,prefix");
            f.WriteLine("repeat,n,count,width,method,build_seconds,query_seconds,total_sse,packed_bytes");
            for(int rep=0;rep<5;rep++) {
                var sw=Stopwatch.StartNew();fit=new BoundaryFit(s,.01);sw.Stop();double boundary=sw.Elapsed.TotalSeconds;
                sw.Restart();var qr=new RangeIndex(s,false);sw.Stop();double qt=sw.Elapsed.TotalSeconds;
                sw.Restart();var gram=new RangeIndex(s,true);sw.Stop();double gt=sw.Elapsed.TotalSeconds;
                sw.Restart();var tiled=new TiledIndex(s);sw.Stop();double tt=sw.Elapsed.TotalSeconds;
                sw.Restart();var prefix=new PrefixMoments(s);sw.Stop();double pt=sw.Elapsed.TotalSeconds;
                foreach(int width in new int[]{1,8,32,128,512,2048,8192,0}) {
                    var windows=new Window[count];
                    for(int i=0;i<count;i++) {
                        int w=width==0 ? (int)Math.Exp(rng.NextDouble()*Math.Log(8193.0)):width;
                        int l=rng.Next(2,s.N-w-1);windows[i]=new Window(l,l+w-1);
                    }
                    for(int sample=0;sample<count;sample+=127) {
                        var z=windows[sample];var p=fit.Bridge(z.L,z.H);
                        diff.WriteLine(String.Join(",",rep,width,z.L,z.H,F(p.Direct(s,z.L,z.H)),F(qr.Score(p,z.L,z.H)),
                            F(tiled.Score(p,z.L,z.H)),F(gram.Score(p,z.L,z.H)),F(prefix.Score(p,z.L,z.H))));
                    }
                    for(int turn=0;turn<5;turn++) {
                        int method=(turn+rep)%5;double sum=0;
                        sw.Restart();
                        foreach(var z in windows) {
                            var p=fit.Bridge(z.L,z.H);
                            sum+=method==0?p.Direct(s,z.L,z.H):method==1?qr.Score(p,z.L,z.H):method==2?gram.Score(p,z.L,z.H):method==3?tiled.Score(p,z.L,z.H):prefix.Score(p,z.L,z.H);
                        }
                        sw.Stop();
                        f.WriteLine(String.Join(",",rep,s.N,count,width,new string[]{"direct","qr","gram","tiled","prefix"}[method],
                            F(boundary+(method==0?0:method==1?qt:method==2?gt:method==3?tt:pt)),F(sw.Elapsed.TotalSeconds),F(sum),
                            method==0?0:method==3?tiled.PackedBytes:method==4?prefix.Bytes:qr.PackedBytes));
                    }
                }
            }
        }
    }
    public static void Main(string[] args) {
        CultureInfo.DefaultThreadCurrentCulture=CultureInfo.InvariantCulture;
        Directory.CreateDirectory("results");
        if(args[0]=="census" || args[0]=="tiled" || args[0]=="extended") {
            bool extended=args[0]=="extended",tiled=args[0]=="tiled" || extended;
            if(tiled)Directory.CreateDirectory(extended?"results/extended":"results/tiled");
            var paths=Directory.GetFiles("inputs","*.tsv").OrderBy(p=>p).ToArray();
            var timer=Stopwatch.StartNew();int workers=Environment.ProcessorCount;
            Parallel.ForEach(paths,new ParallelOptions{MaxDegreeOfParallelism=workers},path=>Census(path,tiled,extended));
            File.WriteAllText(extended?"results/extended/run.txt":tiled?"results/tiled/run.txt":"results/run.txt","series_periods="+paths.Length+"\nlogical_processors="+workers+
                "\nwall_seconds="+F(timer.Elapsed.TotalSeconds)+"\nruntime="+Environment.Version+"\n");
        } else if(args[0]=="bench") Benchmark(args[1],int.Parse(args[2]));
        else if(args[0]=="audit") Audit(args[1],args[2],args[3]);
        else if(args[0]=="precision") Precision();
        else if(args[0]=="scaling") Scaling.Run();
        else if(args[0]=="slopes") SlopeStudy.Run();
        else if(args[0]=="sample") Sampling();
        else throw new ArgumentException("Unknown mode");
    }
}
