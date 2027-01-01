using System;
using System.Collections.Generic;
using System.Diagnostics;
using System.Globalization;
using System.IO;
using System.Linq;
using System.Threading.Tasks;

// Additional comparisons requested in review. All indexes share one bridge calculation.
class Revision {
    static readonly string[] Names={"scan","centered","prefix","gram","tiledgram","qr","tiledqr"};
    static string F(double x){return x.ToString("R",CultureInfo.InvariantCulture);}
    struct Gap{public int L,H;}
    class Kit {
        public Series S;public RangeIndex Qr,Gram;public TiledIndex Tqr,Tgram;public PrefixMoments Prefix;
        public Kit(Series s){S=s;}
        public void Build(int m){
            if(m==2)Prefix=new PrefixMoments(S);else if(m==3)Gram=new RangeIndex(S,true);
            else if(m==4)Tgram=new TiledIndex(S,true);else if(m==5)Qr=new RangeIndex(S,false);
            else if(m==6)Tqr=new TiledIndex(S);
        }
        public Kit All(){for(int m=2;m<7;m++)Build(m);return this;}
        public double Score(int m,Cubic p,int l,int h){
            switch(m){case 0:return p.Direct(S,l,h);case 1:return p.Centered(S,l,h);case 2:return Prefix.Score(p,l,h);
                case 3:return Gram.Score(p,l,h);case 4:return Tgram.Score(p,l,h);case 5:return Qr.Score(p,l,h);default:return Tqr.Score(p,l,h);}
        }
        // Method dispatch sits outside the timed loop.
        public double Batch(int m,BoundaryFit f,Gap[] w){
            double sum=0;
            switch(m){
                case 0:foreach(var g in w)sum+=f.Bridge(g.L,g.H).Direct(S,g.L,g.H);break;
                case 1:foreach(var g in w)sum+=f.Bridge(g.L,g.H).Centered(S,g.L,g.H);break;
                case 2:foreach(var g in w)sum+=Prefix.Score(f.Bridge(g.L,g.H),g.L,g.H);break;
                case 3:foreach(var g in w)sum+=Gram.Score(f.Bridge(g.L,g.H),g.L,g.H);break;
                case 4:foreach(var g in w)sum+=Tgram.Score(f.Bridge(g.L,g.H),g.L,g.H);break;
                case 5:foreach(var g in w)sum+=Qr.Score(f.Bridge(g.L,g.H),g.L,g.H);break;
                default:foreach(var g in w)sum+=Tqr.Score(f.Bridge(g.L,g.H),g.L,g.H);break;
            }
            return sum;
        }
    }
    static void Clean(){GC.Collect();GC.WaitForPendingFinalizers();GC.Collect();}
    static Gap[] Draw(Random rng,int n,int count,int width){
        var w=new Gap[count];
        for(int i=0;i<count;i++){
            int k=width==0?(int)Math.Exp(rng.NextDouble()*Math.Log(8193.0)):width;
            int l=rng.Next(2,n-k-1);w[i]=new Gap{L=l,H=l+k-1};
        }
        return w;
    }
    static void Timing(string path,string output){
        const int count=65536;var s=Series.Read(path);var rng=new Random(535);
        var warm=new Kit(s).All();var wf=new BoundaryFit(s,.01);var ww=Draw(rng,s.N,2000,300);
        for(int z=0;z<5;z++)for(int m=0;m<7;m++)warm.Batch(m,wf,ww);
        using(var f=File.CreateText(output)){
            f.WriteLine("repeat,width,method,boundary,build,query,sse");
            for(int rep=0;rep<15;rep++){
                Clean();var sw=Stopwatch.StartNew();var fit=new BoundaryFit(s,.01);sw.Stop();double boundary=sw.Elapsed.TotalSeconds;
                var kit=new Kit(s);var build=new double[7];
                for(int j=0;j<7;j++){int m=(j+rep)%7;Clean();sw.Restart();kit.Build(m);sw.Stop();build[m]=m<2?0:sw.Elapsed.TotalSeconds;}
                foreach(int width in new[]{1,8,32,128,512,2048,8192,0}){
                    var w=Draw(rng,s.N,count,width);
                    for(int j=0;j<7;j++){
                        int m=(j+rep)%7;sw.Restart();double sum=kit.Batch(m,fit,w);sw.Stop();
                        f.WriteLine(String.Join(",",rep,width,Names[m],F(boundary),F(build[m]),F(sw.Elapsed.TotalSeconds),F(sum)));
                    }
                }
            }
        }
    }
    static Series Synthetic(int size){
        var rng=new Random(991);var t=new double[size];var y=new double[size];var r=new double[size];double time=0;
        for(int i=0;i<size;i++){
            time+=rng.NextDouble()<.02?9:1;t[i]=time;
            y[i]=Math.Sin(.005*time)+.15*Math.Cos(.091*time)+.1*rng.NextDouble();r[i]=1;
        }
        return new Series(t,y,r);
    }
    // Cost components on a grid, followed by independent end-to-end batches that test the predicted winner.
    static void BreakEven(string output){
        using(var f=File.CreateText(output)){
            f.WriteLine("kind,repeat,n,width,queries,strengths,method,seconds");
            foreach(int n in new[]{4096,16384,65536,262144,1048576}){
                var s=Synthetic(n);
                for(int rep=0;rep<5;rep++){
                    var fit=new BoundaryFit(s,.01);var kit=new Kit(s);var sw=new Stopwatch();
                    foreach(int m in new[]{4,5,6}){
                        if(m==5 && n>300000)continue;
                        Clean();sw.Restart();kit.Build(m);sw.Stop();
                        f.WriteLine(String.Join(",","build",rep,n,0,0,0,Names[m],F(sw.Elapsed.TotalSeconds)));
                    }
                    foreach(int k in new[]{64,256,1024,2048}){
                        var w=Draw(new Random(17+rep),n,8192,k);
                        foreach(int m in new[]{0,1,4,5,6}){
                            if(m==5 && n>300000)continue;
                            sw.Restart();kit.Batch(m,fit,w);sw.Stop();
                            f.WriteLine(String.Join(",","query",rep,n,k,w.Length,1,Names[m],F(sw.Elapsed.TotalSeconds)));
                        }
                    }
                }
            }
            foreach(int n in new[]{16384,262144}){
                var s=Synthetic(n);
                for(int rep=0;rep<3;rep++)foreach(int k in new[]{256,2048})foreach(int count in new[]{1000,4000,16000,64000})foreach(int strengths in new[]{1,11}){
                    if((long)k*count*strengths>1500000000L)continue;
                    var w=Draw(new Random(71+rep),n,count,k);
                    foreach(int m in rep%2==0?new[]{0,6}:new[]{6,0}){
                        Clean();var sw=Stopwatch.StartNew();var kit=new Kit(s);kit.Build(m);
                        for(int q=0;q<strengths;q++)kit.Batch(m,new BoundaryFit(s,Math.Pow(10,q-8)),w);
                        sw.Stop();f.WriteLine(String.Join(",","batch",rep,n,k,count,strengths,Names[m],F(sw.Elapsed.TotalSeconds)));
                    }
                }
            }
        }
    }
    // One process per method and size, so the peak belongs to that method alone.
    static void Memory(int method,int n){
        var s=Synthetic(n);Clean();long data=GC.GetTotalMemory(true);
        var fit=new BoundaryFit(s,.01);long states=GC.GetTotalMemory(true)-data;
        var kit=new Kit(s);kit.Build(method);long index=GC.GetTotalMemory(true)-data-states;
        double sum=kit.Batch(method,fit,Draw(new Random(5),n,65536,1024));
        var p=Process.GetCurrentProcess();p.Refresh();
        Console.WriteLine(String.Join(",",Names[method],n,data,states,index,p.PeakWorkingSet64,p.PeakPagedMemorySize64,F(sum)));
        GC.KeepAlive(kit);GC.KeepAlive(fit);GC.KeepAlive(s);
    }
    // Requests are lo,hi,q,tag.  Coefficients are kept so scoring can be checked separately.
    static void Audit(string source,string requests,string output){
        var s=Series.Read(source);var kit=new Kit(s).All();
        using(var f=File.CreateText(output)){
            f.WriteLine("lo,hi,q,tag,"+String.Join(",",Names)+",a,b,c,d,origin,invspan");
            foreach(var group in File.ReadAllLines(requests).Select(x=>x.Split(',')).GroupBy(x=>x[2])){
                var fit=new BoundaryFit(s,double.Parse(group.Key,CultureInfo.InvariantCulture));
                foreach(var x in group){
                    int l=int.Parse(x[0]),h=int.Parse(x[1]);var p=fit.Bridge(l,h);
                    f.WriteLine(String.Join(",",l,h,group.Key,x[3],String.Join(",",Enumerable.Range(0,7).Select(m=>F(kit.Score(m,p,l,h)))),
                        F(p.A),F(p.B),F(p.C),F(p.D),F(p.Origin),F(p.InvSpan)));
                }
            }
        }
    }
    static void Poly(string path,string coefs){
        // Near-cubic data of the stress test, one file per amplitude. The polynomial is supplied.
        const int size=16384;var t=Enumerable.Range(0,size).Select(i=>i+.17*Math.Sin(i)).ToArray();
        var noise=new Random(207);var e=t.Select(i=>2*noise.NextDouble()-1).ToArray();
        var p=new Cubic{A=1,B=-2,C=.7,D=.8,Origin=0,InvSpan=1.0/size};
        foreach(double amp in new[]{1e-2,1e-4,1e-6,1e-8,1e-10,1e-12}){
            var y=t.Select((v,i)=>p.Value(v*p.InvSpan)+amp*e[i]).ToArray();
            string name="poly"+amp.ToString("E0",CultureInfo.InvariantCulture);
            File.WriteAllLines(path+"/"+name+".tsv",t.Select((v,i)=>F(v)+"\t"+F(y[i])));
            var kit=new Kit(new Series(t,y,t.Select(i=>1.0).ToArray())).All();var rng=new Random(212);
            using(var f=File.CreateText(coefs+"/"+name+".csv")){
                f.WriteLine("lo,hi,q,tag,"+String.Join(",",Names)+",a,b,c,d,origin,invspan");
                for(int j=0;j<400;j++){
                    int w=(int)Math.Exp(Math.Log(8)+rng.NextDouble()*Math.Log(8192.0/8));int l=rng.Next(size-w),h=l+w-1;
                    f.WriteLine(String.Join(",",l,h,0,F(amp),String.Join(",",Enumerable.Range(0,7).Select(m=>F(kit.Score(m,p,l,h)))),
                        F(p.A),F(p.B),F(p.C),F(p.D),F(p.Origin),F(p.InvSpan)));
                }
            }
        }
    }
    static Gap[] Windows(Series s,double first,double last,double step,double width){
        var g=new List<Gap>();int l=0,r=0;
        for(long k=0;;k++){
            double start=first+k*step;if(start+width>last)break;
            while(l<s.N && s.T[l]<start)l++;while(r<s.N && s.T[r]<start+width)r++;
            if(l>=2 && r<=s.N-2 && r>l)g.Add(new Gap{L=l,H=r-1});
        }
        return g.ToArray();
    }
    // spec lines: input,first,last,step,widths(;).  Models are log10 q, "zero" for q=0 and "line".
    static void Census(string spec,string output){
        var specs=File.ReadAllLines(spec).Select(x=>x.Split(',')).ToArray();var rows=new string[specs.Length];
        var models=new[]{"line","zero"}.Concat(Enumerable.Range(-16,19).Select(x=>x.ToString())).ToArray();
        Parallel.For(0,specs.Length,new ParallelOptions{MaxDegreeOfParallelism=18},i=>{
            var x=specs[i];var s=Series.Read(x[0]);var index=new TiledIndex(s);var lines=new List<string>();
            var widths=x[4].Split(';').Select(v=>double.Parse(v,CultureInfo.InvariantCulture)).ToArray();
            var sets=widths.Select(w=>Windows(s,double.Parse(x[1],CultureInfo.InvariantCulture),double.Parse(x[2],CultureInfo.InvariantCulture),double.Parse(x[3],CultureInfo.InvariantCulture),w)).ToArray();
            foreach(var m in models){
                var fit=m=="line"?null:new BoundaryFit(s,m=="zero"?0:Math.Pow(10,int.Parse(m)));
                for(int k=0;k<widths.Length;k++){
                    double sum=0;long targets=0;
                    foreach(var g in sets[k]){var p=fit==null?Cubic.Line(s,g.L,g.H):fit.Bridge(g.L,g.H);sum+=index.Score(p,g.L,g.H);targets+=g.H-g.L+1;}
                    lines.Add(String.Join(",",Path.GetFileNameWithoutExtension(x[0]),F(widths[k]),m,s.N,sets[k].Length,targets,F(sum)));
                }
            }
            rows[i]=String.Join("\n",lines);
        });
        File.WriteAllText(output,"series,width,model,n,placements,targets,sse\n"+String.Join("\n",rows)+"\n");
    }
    // How far is a sampled loss from the exhaustive one, and does it select the same strength?
    static void Sampling(string spec,string output){
        var specs=File.ReadAllLines(spec).Select(x=>x.Split(',')).ToArray();var rows=new string[specs.Length];
        Parallel.For(0,specs.Length,new ParallelOptions{MaxDegreeOfParallelism=18},i=>{
            var x=specs[i];var s=Series.Read(x[0]);var index=new TiledIndex(s);var lines=new List<string>();var rng=new Random(9000+i);
            var fits=Enumerable.Range(-16,19).Select(k=>new BoundaryFit(s,Math.Pow(10,k))).ToArray();
            foreach(var wtext in x[4].Split(';')){
                var g=Windows(s,double.Parse(x[1],CultureInfo.InvariantCulture),double.Parse(x[2],CultureInfo.InvariantCulture),double.Parse(x[3],CultureInfo.InvariantCulture),double.Parse(wtext,CultureInfo.InvariantCulture));
                var all=new double[fits.Length][];
                for(int k=0;k<fits.Length;k++)all[k]=g.Select(w=>index.Score(fits[k].Bridge(w.L,w.H),w.L,w.H)).ToArray();
                double count=g.Sum(w=>(double)(w.H-w.L+1));var exact=all.Select(v=>Math.Sqrt(v.Sum()/count)).ToArray();int best=Array.IndexOf(exact,exact.Min());
                foreach(int draws in new[]{32,128,512}){
                    int agree=0;var err=new double[400];var regret=new double[400];
                    for(int rep=0;rep<400;rep++){
                        var sum=new double[fits.Length];double c=0;
                        for(int d=0;d<draws;d++){int z=rng.Next(g.Length);c+=g[z].H-g[z].L+1;for(int k=0;k<sum.Length;k++)sum[k]+=all[k][z];}
                        int pick=Array.IndexOf(sum,sum.Min());if(pick==best)agree++;
                        err[rep]=Math.Abs(Math.Sqrt(sum[best]/c)/exact[best]-1);regret[rep]=exact[pick]/exact[best]-1;
                    }
                    Array.Sort(err);Array.Sort(regret);
                    lines.Add(String.Join(",",Path.GetFileNameWithoutExtension(x[0]),wtext,g.Length,best-16,F(exact[best]),draws,F(agree/400.0),F(err[200]),F(err[380]),F(regret[380])));
                }
            }
            rows[i]=String.Join("\n",lines);
        });
        File.WriteAllText(output,"series,width,placements,best,rmse,draws,agree,median_error,p95_error,p95_regret\n"+String.Join("\n",rows)+"\n");
    }
    static void Main(string[] a){
        CultureInfo.DefaultThreadCurrentCulture=CultureInfo.InvariantCulture;CultureInfo.CurrentCulture=CultureInfo.InvariantCulture;
        switch(a[0]){
            case "timing":Timing(a[1],a[2]);break;case "breakeven":BreakEven(a[1]);break;
            case "memory":Memory(int.Parse(a[1]),int.Parse(a[2]));break;case "audit":Audit(a[1],a[2],a[3]);break;
            case "poly":Poly(a[1],a[2]);break;case "census":Census(a[1],a[2]);break;case "sampling":Sampling(a[1],a[2]);break;
            default:throw new ArgumentException("Unknown mode");
        }
    }
}
