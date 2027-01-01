<div align="center">

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="assets/banner-dark.svg">
  <img src="assets/banner-light.svg" alt="ESS: exhaustive smoothing spline block cross-validation. A curve bridges a withheld block, and at most four small QR factors give its score." width="100%">
</picture>

<br><br>

![C#](https://img.shields.io/badge/C%23-.NET%20Framework%204.x-246CA5?style=flat-square) ![Python](https://img.shields.io/badge/Python-3.12-246CA5?style=flat-square&logo=python&logoColor=white) ![Platform](https://img.shields.io/badge/Windows-x64-424B52?style=flat-square) ![Setup](https://img.shields.io/badge/setup-O(n)-00786E?style=flat-square) ![Long query](https://img.shields.io/badge/long%20query-%E2%89%A4%204%20factors-00786E?style=flat-square)

**[Quick start](#quick-start)** &nbsp;·&nbsp; **[How it works](#how-it-works)** &nbsp;·&nbsp; **[Performance](#performance)** &nbsp;·&nbsp; **[Reproduce](#reproduce-the-study)** &nbsp;·&nbsp; **[Code map](#code-map)**

</div>

<br>

ESS cross-validates a cubic smoothing spline on **every** placement of a deleted block, at every smoothing strength. It compresses the deleted observations once into small triangular factors. After that, scoring a long block costs the same whether it holds 500 observations or 8,000.

This is the code for *Exhaustive Smoothing Spline Block Cross-Validation Using Tiled QR Factorizations*.

<table>
<tr>
<td align="center" width="25%"><h3>37.9×</h3>faster than the better of two direct scans on blocks of 8,192 observations, setup included</td>
<td align="center" width="25%"><h3>268 million</h3>scores over a twelve-station air-quality archive in 6.07 s on 20 threads</td>
<td align="center" width="25%"><h3>5 digits</h3>kept on near-cubic data where Gram matrices on the same tiles lose all of them</td>
<td align="center" width="25%"><h3>1 index</h3>serves every smoothing strength, down to the affine limit <i>q</i> = 0</td>
</tr>
</table>

## Quick start

You need 64-bit Windows with .NET Framework 4.x, which already includes the C# compiler. The library is two files with no dependencies.

Save this as `src/Demo.cs`:

```csharp
using System;

class Demo {
    static void Main() {
        // An irregular record: time, response, measurement variance.
        int n = 20000;
        var rng = new Random(1);
        double[] t = new double[n], y = new double[n], r = new double[n];
        for (int i = 0; i < n; i++) {
            t[i] = i + 0.3 * rng.NextDouble();
            y[i] = Math.Sin(0.01 * t[i]) + 0.1 * rng.NextDouble();
            r[i] = 1;
        }
        var data  = new Series(t, y, r);
        var index = new TiledIndex(data);            // built once, O(n)

        foreach (double q in new[] { 0, 1e-6, 1e-4, 1e-2 }) {
            var fit = new BoundaryFit(data, q);      // two sweeps per strength
            double sse = 0;
            int k = 168, placements = 0;
            for (int lo = 2; lo + k <= n - 2; lo++, placements++) {
                Cubic gap = fit.Bridge(lo, lo + k - 1);      // curve without the block
                sse += index.Score(gap, lo, lo + k - 1);     // squared error on the block
            }
            Console.WriteLine("q = {0,-6}  placements = {1}  RMSE = {2:F4}",
                q, placements, Math.Sqrt(sse / ((double)placements * k)));
        }
    }
}
```

Compile and run it in PowerShell:

```powershell
cd src
$csc = "$env:WINDIR\Microsoft.NET\Framework64\v4.0.30319\csc.exe"
& $csc /optimize+ /platform:x64 Demo.cs IntervalSpline.cs TiledIndex.cs
.\Demo.exe
```

```text
q = 0       placements = 19829  RMSE = 0.7177
q = 1E-06   placements = 19829  RMSE = 0.0741
q = 0.0001  placements = 19829  RMSE = 0.0379
q = 0.01    placements = 19829  RMSE = 0.0830
```

> [!TIP]
> `q` is the process intensity, so a larger value means less smoothing. A block needs at least two retained observations on each side.

## How it works

The observations that fit the curve and those that score it never overlap. ESS reduces them separately and brings them together once, at the score.

```mermaid
flowchart LR
    A([Record]) --> B[Retained observations]
    A --> C[Withheld observations]
    B --> D["Forward and reverse sweeps<br/>once per strength"]
    D --> E["2 × 2 interface solve<br/>cubic across the gap"]
    C --> F["Tiled QR factors<br/>once per record"]
    E --> G(["Score of the block"])
    F --> G
    classDef fit fill:#246CA5,stroke:#246CA5,color:#ffffff
    classDef held fill:#C45716,stroke:#C45716,color:#ffffff
    classDef score fill:#00786E,stroke:#00786E,color:#ffffff
    class B,D,E fit
    class C,F held
    class G score
```

For a block split into parts $I$, the score is

```math
\sum_{i\in\mathrm{block}} (f(t_i)-y_i)^2 = \sum_{I} \lVert R_I v_I\rVert_2^2
```

where $R_I$ is a 5 × 5 triangular factor of the withheld data and $v_I$ holds the coefficients of the cubic. The factors contain nothing about the fit, so they can be reused for every strength. They return a residual norm directly, so a small error is not the difference of large sums.

| Scorer | Setup | Query | Storage | Sensitivity |
| :-- | :-- | :-- | :-- | :-- |
| Direct scan | none | $O(k)$ | $O(n)$ | pointwise |
| Global prefix moments | $O(n)$ | $O(1)$ | $O(n)$ | $\kappa^2$, global span |
| Tiled Gram | $O(n)$ | $O(1)$ | $O(n)$ | $\kappa^2$ |
| Dyadic QR | $O(n\log n)$ | $O(1)$ | $O(n\log n)$ | $\kappa$ |
| **Tiled QR** | $O(n)$ | $O(1)$ | $O(n)$ | $\kappa$ |

<sub>For a block of <i>k</i> observations in a record of <i>n</i>. Tiled methods scan a block that lies inside one tile of about log₂ <i>n</i> observations.</sub>

## Performance

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="assets/speed-dark.svg">
  <img src="assets/speed-light.svg" alt="Query time against block length. At 8,192 observations the faster scan takes 941 ms and tiled QR takes 11.7 ms." width="100%">
</picture>

Tiled QR overtakes scanning between 128 and 512 observations. For shorter blocks, a scan is the quicker choice.

<details>
<summary><b>All timings</b></summary>

<br>

Median milliseconds for 65,536 queries over 15 repetitions. The last column includes setup and compares tiled QR with the faster scan.

| Block length | Direct scan | Centred scan | Tiled Gram | Dyadic QR | Tiled QR | Speedup |
| --: | --: | --: | --: | --: | --: | --: |
| 1 | 3.0 | 3.5 | 3.6 | 3.4 | 3.5 | 0.3× |
| 8 | 4.3 | 4.5 | 7.5 | 8.0 | 7.6 | 0.3× |
| 32 | 7.1 | 7.7 | 12.2 | 7.9 | 12.1 | 0.3× |
| 128 | 18.2 | 17.3 | 14.1 | 8.0 | 13.7 | 0.8× |
| 512 | 61.7 | 61.5 | 13.7 | 7.5 | 13.4 | 2.6× |
| 2,048 | 265 | 234 | 13.4 | 7.3 | 13.2 | 9.7× |
| 8,192 | 1,019 | 941 | 11.6 | 6.3 | 11.7 | **37.9×** |

Measured on one thread of an Intel Core i9-10900X. Your timings will differ.

</details>

<details>
<summary><b>Accuracy on near-cubic data</b></summary>

<br>

Median relative error of the squared residual norm against 60-digit arithmetic, for 400 queries per row. Both methods use the same tiles.

| Perturbation | Tiled QR | Tiled Gram | Negative Gram scores |
| --: | --: | --: | --: |
| 10⁻² | 1.1 × 10⁻¹⁵ | 1.9 × 10⁻¹⁵ | 0 |
| 10⁻⁶ | 5.2 × 10⁻¹² | 1.2 × 10⁻⁸ | 0 |
| 10⁻¹⁰ | 6.4 × 10⁻⁸ | 9.9 × 10⁻¹ | 95 |
| 10⁻¹² | 6.2 × 10⁻⁶ | 1.1 × 10⁴ | 176 |

</details>

## Reproduce the study

One script compiles the C# programs, prepares both data sets, runs every experiment and writes the tables and plot data.

**1. Install the Python packages** (Python 3.12)

```powershell
pip install numpy==2.5.5 scipy==1.18.1 pandas==3.1.2 xlrd==2.0.2
```

**2. Download the two data sets**

| Data | Save as | Source |
| :-- | :-- | :-- |
| Beijing Multi-Site Air Quality | `src/beijing.zip` | [UCI archive](https://archive.ics.uci.edu/static/public/501/beijing+multi+site+air+quality+data.zip) |
| NGRIP ice core | `src/revision/source/NGRIP_d18O_and_dust_5cm.xls` | [Centre for Ice and Climate](https://www.iceandclimate.nbi.ku.dk/data/) |

**3. Run everything**

```powershell
cd src
python reproduce.py
```

Tables appear in `src/tables`, plot data in `src/figures`, and raw results in `src/results` and `src/revision/results`. The full run took about 7 minutes on a 10-core Intel Core i9-10900X. The census and the high-precision checks use many cores, so leave the machine idle while timings run.

<details>
<summary><b>Data checksums (SHA-256)</b></summary>

<br>

The scripts stop if a file does not match.

```text
b04da438b2f331ac0ffd45aebdfec0d20d2367feb5f6948c4b1f7ce1191e33c4  beijing.zip
d975b957b2438fa0cdcd07900487ec1c9fd93b83dfa95c5f7624993a6505876f  NGRIP_d18O_and_dust_5cm.xls
```

</details>

## Code map

```text
src/
├── IntervalSpline.cs       Sweeps, interface solve, scans, dyadic QR and Gram indexes
├── TiledIndex.cs           Linear-size tiled QR and Gram indexes
├── PrefixMoments.cs        Compensated global moments, used as a baseline
│
├── Study.cs                Air-quality census, timing, precision and sampling
├── Scaling.cs              Records of 4,096 to 1,048,576 observations
├── SlopeStudy.cs           Effect of the fitted slopes at the edges of a gap
├── CalendarCost.cs         Cost on chronological outage windows
├── HybridAudit.cs          Moments with a length cutoff against tiled QR
├── Revision.cs             Seven-way comparison, memory, break-even and ice cores
│
├── reproduce.py            Runs everything in order
├── prepare.py              Air-quality inputs
├── verify.py               Independent refits with SciPy and 70-digit arithmetic
├── analyze.py              Tables and plot data
├── diagnostics.py          Sensitivity, slope and sampling summaries
├── calendar_summary.py     Summary of the chronological workloads
├── small_scores.py         90-digit rescoring of very small errors
└── revision_*.py           Ice-core inputs, 60- and 70-digit checks, stability tests, tables
```

## Data credits

The air-quality records are Song Chen's *Beijing Multi-Site Air Quality* (UCI Machine Learning Repository, 2017, [doi:10.24432/C5RK5G](https://doi.org/10.24432/C5RK5G)), shared under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The ice-core records come from the North Greenland Ice Core Project through the Centre for Ice and Climate, University of Copenhagen. Neither data set is redistributed here.
