import hashlib,pathlib,collections
N=84;D=16;g=3;A=3**g;d=7
K=3**25; v=((32*3**20+92064214136)*pow(14755320499*16,-1,K))%K
stats=collections.Counter()
path=pathlib.Path('sharded-84.tsv')
old=-1
with path.open() as f:
 for line in f:
  j,L,h,c,ca,co,w=map(int,line.split())
  assert (j,L)==(4,N) and old<w<2**83;old=w
  cc,hh=-14,0
  for m in range(82,-1,-1):
   cc*=2
   if w>>m&1:
    cc-=3**hh; hh+=1
    if hh<=25: assert (cc+27*2**(84-m)*v)%3**hh==0
  assert (h,c,ca,co)==(hh,cc,27*(2**84+3**hh),cc-7*3**hh)
  assert 27*2**84<16*3**h
  stats[h]+=1
print(sum(stats.values()),dict(sorted(stats.items())),hashlib.sha256(path.read_bytes()).hexdigest())
