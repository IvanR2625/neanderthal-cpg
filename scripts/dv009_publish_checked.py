"""Copy a validated scratch directory to a new project directory, preserving source.
Does not delete input and is not a scientific protocol acceptance check.
"""
import argparse,hashlib,json,os,shutil,tempfile
from pathlib import Path
p=argparse.ArgumentParser();p.add_argument('source',type=Path);p.add_argument('destination',type=Path);a=p.parse_args()
src=a.source.resolve();dst=a.destination.resolve();manifest=src/'staging_integrity.json'
if not manifest.is_file() or not dst.parent.is_dir() or dst.exists():raise SystemExit('Missing integrity manifest/parent, or destination exists')
record=json.loads(manifest.read_text());entries=record['files']
if not entries:raise SystemExit('Empty manifest')
expected={r['path'] for r in entries}
actual={str(f.relative_to(src)) for f in src.rglob('*') if f.is_file() and f!=manifest}
if actual!=expected or any(f.is_symlink() for f in src.rglob('*')):raise SystemExit('Unexpected/missing files or symbolic links')
def sha(path):
 h=hashlib.sha256()
 with path.open('rb') as f:
  for block in iter(lambda:f.read(1024*1024),b''):h.update(block)
 return h.hexdigest()
for r in entries:
 f=(src/r['path']).resolve()
 if not f.is_relative_to(src) or not f.is_file() or f.stat().st_size!=r['size'] or sha(f)!=r['sha256']:raise SystemExit(f'Source check failed: {r["path"]}')
lock=dst.parent/('.'+dst.name+'.publish-lock')
try:lock.mkdir()
except FileExistsError:raise SystemExit('Publication lock already exists')
staging=Path(tempfile.mkdtemp(prefix='.'+dst.name+'.partial-',dir=dst.parent))
try:
 shutil.copytree(src,staging,dirs_exist_ok=True,symlinks=False)
 for r in entries:
  f=staging/r['path']
  if not f.is_file() or f.stat().st_size!=r['size'] or sha(f)!=r['sha256']:raise RuntimeError(f'Copy verification failed: {r["path"]}')
 if dst.exists():raise FileExistsError(dst)
 os.rename(staging,dst)
 print('Verified copy created:',dst,'; source retained:',src)
finally:
 if staging.exists():shutil.rmtree(staging)
 lock.rmdir()
