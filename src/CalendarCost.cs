using System;
using System.Collections.Generic;
using System.Diagnostics;
using System.Globalization;
using System.IO;
using System.Linq;

class CalendarCost {
    struct Gap { public int First,Last; }
    static Gap[] Windows(Series s,int hours) {
        var gaps=new List<Gap>();
        int l=0,r=0;
        for(int start=0;start+hours<=17544;start++){
            while(l<s.N && s.T[l]<start)l++;
            while(r<s.N && s.T[r]<start+hours)r++;
            if(l>=2 && r<=s.N-2 && l<r)gaps.Add(new Gap{First=l,Last=r-1});
        }
        return gaps.ToArray();
    }
    static void Batch(StreamWriter output,Series s,string series,Gap[] gaps,int width,int rep,int method){
        var clock=Stopwatch.StartNew();
        var tiled=method==1?new TiledIndex(s):null;
        var gram=method==2?new RangeIndex(s,true):null;
        double total=0;
        foreach(int exponent in new[]{-2,-8,-7,-6,-5,-4,-3,-1,0,1,2}){
            var fit=new BoundaryFit(s,Math.Pow(10,exponent));
            foreach(var g in gaps){
                var p=fit.Bridge(g.First,g.Last);
                total+=method==0?p.Direct(s,g.First,g.Last):method==1?tiled.Score(p,g.First,g.Last):gram.Score(p,g.First,g.Last);
            }
            if(exponent==-2 || exponent==2){
                clock.Stop();
                if(output!=null)output.WriteLine(String.Join(",",series,width,rep,method,exponent==-2?1:11,gaps.Length,
                    clock.Elapsed.TotalSeconds.ToString("R"),total.ToString("R")));
                clock.Start();
            }
        }
    }
    static void Main(){
        CultureInfo.CurrentCulture=CultureInfo.InvariantCulture;
        using(var output=File.CreateText("results/calendar_cost.csv")){
            output.WriteLine("series,hours,repeat,method,candidates,windows,seconds,sse");
            foreach(var path in Directory.GetFiles("inputs","Dongsi_*_test.tsv").OrderBy(p=>p)){
                var s=Series.Read(path);
                var warm=Windows(s,24).Take(32).ToArray();
                for(int m=0;m<3;m++)Batch(null,s,"",warm,24,0,m);
                foreach(int w in new[]{1,6,12,24,48,72,168,336,720}){
                    var gaps=Windows(s,w);
                    for(int rep=0;rep<3;rep++)
                        for(int j=0;j<3;j++)
                            Batch(output,s,Path.GetFileNameWithoutExtension(path),gaps,w,rep,(rep+j)%3);
                }
            }
        }
    }
}
