from pathlib import Path
import hashlib,tarfile
root=Path(__file__).resolve().parents[1]
for line in (root/'release/INFERENCE_SHA256SUMS.txt').read_text().splitlines():
 h,p=line.split('  ',1);assert hashlib.sha256((root/p).read_bytes()).hexdigest()==h,p
for p in root.rglob('*'):
 if not p.is_file() or '.git' in p.parts:continue
 assert p.suffix.lower() not in {'.rds','.rda','.rdata','.fcs','.xlsx','.h5','.h5ad','.bam','.fastq','.npz'},str(p)
with tarfile.open(root/'dist/TALLBMDeconv_0.1.2.tar.gz') as t:
 for m in t.getmembers():
  if m.isfile():
   rel=Path(m.name).relative_to('TALLBMDeconv')
   assert not rel.as_posix().startswith(('release/','dist/','.git/')),m.name
   if rel.suffix.lower() in {'.rds','.rda','.rdata','.fcs','.xlsx','.h5','.h5ad','.npz'}:
    assert rel.as_posix()=='build/vignette.rds',m.name
   elif (root/rel).is_file():
    if rel.as_posix()!='DESCRIPTION':assert t.extractfile(m).read()==(root/rel).read_bytes(),m.name
print('PASS_CODE_ONLY_SOURCE_AND_ARCHIVE_ALIGNMENT')
