"""Prepare the original UCI archive for the C# experiment runner."""
import csv
import hashlib
import io
from datetime import datetime, timedelta
from pathlib import Path
import zipfile

root = Path(__file__).resolve().parent
source = root / 'beijing.zip'
digest = hashlib.sha256(source.read_bytes()).hexdigest()
assert digest == 'b04da438b2f331ac0ffd45aebdfec0d20d2367feb5f6948c4b1f7ce1191e33c4'
pollutants = ('PM2.5', 'PM10', 'SO2', 'NO2', 'CO', 'O3')
dest = root / 'inputs'
dest.mkdir(exist_ok=True)
with zipfile.ZipFile(source) as outer:
    nested = outer.read('PRSA2017_Data_20130301-20170228.zip')
with zipfile.ZipFile(io.BytesIO(nested)) as archive:
    for member in sorted(archive.namelist()):
        if not member.endswith('.csv'):
            continue
        with archive.open(member) as stream:
            rows = list(csv.DictReader(io.TextIOWrapper(stream, encoding='utf-8-sig')))
        start = datetime(2013, 3, 1)
        split = (datetime(2015, 3, 1) - start).days * 24
        assert len(rows) == 35064
        for i, row in enumerate(rows):
            assert start + timedelta(hours=i) == datetime(*(int(row[k]) for k in ('year','month','day','hour')))
        for key in pollutants:
            for phase, first, last in [('train', 0, split), ('test', split, len(rows))]:
                path = dest / ('%s_%s_%s.tsv' % (rows[0]['station'], key, phase))
                with path.open('w') as file:
                    for i in range(first, last):
                        if rows[i][key] not in ('NA', ''):
                            file.write('%d\t%s\n' % (i-first, rows[i][key]))
print('Prepared', len(list(dest.glob('*.tsv'))), 'series-periods.')
