"""Rescore the flagged binary64 bridges at 90 decimal digits."""
import csv
from decimal import Decimal, localcontext
from functools import lru_cache
from pathlib import Path

root = Path(__file__).resolve().parent
def exact(text):
    return Decimal.from_float(float(text))

@lru_cache(maxsize=2)
def series(name):
    return [tuple(map(exact, row[:2])) for row in csv.reader(
        (root/'inputs'/(name+'.tsv')).read_text().splitlines(), delimiter='\t')]

with localcontext() as ctx, (root/'results/small_scores.csv').open() as source, (
        root/'results/small_scores_reference.csv').open('w',newline='') as target:
    ctx.prec = 90
    writer=csv.writer(target)
    writer.writerow(['series','query','length','reference','direct','tiled'])
    for row in csv.DictReader(source):
        lo,hi=int(row['lo']),int(row['hi'])
        a,b,c,d,origin,invspan=(exact(row[k]) for k in ('a','b','c','d','origin','invspan'))
        score=Decimal(0)
        for t,y in series(row['series'])[lo:hi+1]:
            u=(t-origin)*invspan
            score+=((((d*u+c)*u+b)*u+a)-y)**2
        writer.writerow([row['series'],row['query'],hi-lo+1,score,row['direct'],row['tiled']])

with (root/'results/small_scores_reference.csv').open() as source, (
        root/'figures/small-scores.csv').open('w',newline='') as target:
    writer=csv.writer(target)
    writer.writerow(['reference','directerr','tilederr'])
    for row in csv.DictReader(source):
        if float(row['direct'])>0:
            ref=Decimal(row['reference'])
            writer.writerow([float(ref),*[float(abs(exact(row[k])/ref-1)) for k in ('direct','tiled')]])
