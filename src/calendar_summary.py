"""Summarize the chronological workloads at a common station."""
import pandas as pd
from pathlib import Path

root = Path(__file__).resolve().parent
raw = pd.read_csv(root / 'results/calendar_cost.csv')
keys = ['series', 'hours', 'candidates']
times = raw.pivot_table(index=keys, columns='method', values='seconds', aggfunc='median')
assert len(raw) == 6*9*3*3*2 and raw.seconds.gt(0).all()
scores = raw.pivot(index=keys+['repeat'], columns='method', values='sse')
error = scores.sub(scores[0], axis=0).abs().div(scores[0], axis=0).max()
speed = pd.DataFrame({'tiled': times[0]/times[1], 'gram': times[0]/times[2]})
by_width = speed.groupby(['hours', 'candidates']).median().unstack()
by_width.columns = [f'{method}{h}' for method,h in by_width.columns]
by_width.to_csv(root/'figures/calendar-cost.csv', float_format='%.17g')
print(by_width.round(3))
print('Maximum scaled total differences',error.to_dict())
print('Station-specific tiled speedup extrema across pollutants')
print(speed.tiled.groupby(['hours','candidates']).agg(['min','max']).round(3))
