using System;
using System.IO;
using System.Linq;
using System.Threading.Tasks;
using System.Globalization;

class SlopeStudy {
    public static void Run() {
        var choices=File.ReadAllLines("results/week_choices.csv").Skip(1).ToArray();
        var output=new string[choices.Length];
        Parallel.For(0,choices.Length,idx=>{
            var f=choices[idx].Split(',');
            var data=Series.Read("inputs/"+f[0]+"_"+f[1]+"_test.tsv");
            var fit=new BoundaryFit(data,Math.Pow(10,int.Parse(f[4])));
            var matched=new BoundaryFit(data,Math.Pow(10,int.Parse(f[3])));
            var index=new TiledIndex(data);
            double[,] sums=new double[24,3];long[] counts=new long[24];
            var epoch=new DateTime(2015,3,1);int l=0,r=0;
            for(int start=0;start<=17544-168;start++) {
                while(l<data.N && data.T[l]<start)l++;
                while(r<data.N && data.T[r]<start+168)r++;
                if(l<2 || r>data.N-2 || l==r)continue;
                var day=epoch.AddHours(start);int bin=(day.Year-2015)*12+day.Month-3;
                var original=fit.Bridge(l,r-1);var zero=original;
                double change=zero.B+zero.C+zero.D;
                zero.B=0;zero.C=3*change;zero.D=-2*change;
                sums[bin,0]+=index.Score(original,l,r-1);
                sums[bin,1]+=index.Score(zero,l,r-1);
                sums[bin,2]+=index.Score(matched.Bridge(l,r-1),l,r-1);
                counts[bin]+=r-l;
            }
            output[idx]=String.Join("\n",Enumerable.Range(0,24).Select(m=>String.Join(",",f[0],f[1],
                epoch.AddMonths(m).ToString("yyyy-MM"),counts[m],sums[m,0].ToString("R",CultureInfo.InvariantCulture),
                sums[m,1].ToString("R",CultureInfo.InvariantCulture),sums[m,2].ToString("R",CultureInfo.InvariantCulture))));
        });
        File.WriteAllText("results/weekly_slope.csv","site,pollutant,month,targets,single,zero,matched\n"+
            String.Join("\n",output)+"\n");
    }
}
