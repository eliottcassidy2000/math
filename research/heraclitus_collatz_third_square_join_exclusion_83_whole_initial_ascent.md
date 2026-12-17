# Third fresh Collatz raw-square join excluded through 83 inverses on the fixed ascent

For the genuine (32,32) pair and every rung k≥7, a third fresh raw-square join from below is excluded through **83 inverse steps** at every landing on the initial repeated-110 ascent. **The pair itself survives.** The added case is landing 4 at length 83. The [whole-ascent certificate through 82](https://github.com/eliottcassidy2000/math/blob/b87b6d3064b51c6da32fc72f9993c0b5709adc6e/research/heraclitus_collatz_third_square_join_exclusion_82_whole_initial_ascent.md) supplies shorter cases. [Landing 5](https://github.com/eliottcassidy2000/math/blob/c555a67a59a2ec3f92e32823201b5240490b5cb8/research/collatz-landing-five-excluded-through-86.md) and [later landings](https://github.com/eliottcassidy2000/math/blob/785cae276a445de7bd798f9751038a98e9ed9a19/research/collatz-third-join-exclusion-76-away-from-landing-four.md) already reach 86. This bounds inverse length in a named family, not the range of starting integers, and is not a Collatz proof.

## Exact ledger and the two late vetoes

The 493 prefix shards give **1,034,534** distinct candidate tapes after the initial filters. **1,845** use the full linked test. Of these, the existing prime ceiling of 30,000 leaves precisely **two**, both at odd count 54; they are rejected by **82,241** and **139,969**, respectively. *Neither is an integer witness.* A separate test enumerates every exponent in the full norm-one group at each added prime, not just a sampled Pell stride. Using the same ternary, dyadic, and original-Pell congruences together leaves the following exhaustive rows:

| Prime | Norm-group modulus | Allowed exponent → residue of squared-source expression |
| --- | ---: | --- |
| 82,241 | 82,242 | 13402 → 45067; 15103 → 75136; 54523 → 45067; 56224 → 75136 |
| 139,969 | 139,968 | 46741 → 118187; 136408 → 76408 |

Every listed residue is a nonzero nonsquare. Both primes were verified by trial division. For landing 4 use exactly the [linked verifier and definitions of the common exponent](https://github.com/eliottcassidy2000/math/blob/620c27929ee902fe355287ad7da7a5915aabfd71/research/collatz-third-square-join-early-landings-shared-56-state-bank.md). The local phase marks are not separate witnesses: at a candidate exponent the four congruences have to be compatible pairwise by gcd, which is equivalent to a common integral exponent by generalized CRT. Using a full norm-group multiple in place of the unit's exact order is safe; the independent program below confirms closure of the unit at the group bound on both primes.

At h = 53,…,62 the ordered TSV counts are 485560 / 397939 / 84949 / 51483 / 9213 / 4770 / 551 / 55 / 10 / 4. Reconstructing every tape's coefficients, its early ternary congruences and the final slope independently gives exactly the same ledger and hash. The chunk counts are 129562 / 129453 / 129142 / 129233 / 129702 / 129438 / 129229 / 128775, with full linked counts 227 / 215 / 245 / 256 / 224 / 205 / 238 / 235. The prior-bank JSON intentionally retains the two residual tapes before the second-stage vetoes.

    6ce563dd4f994fac37c4f933ebd07acd9e379641827604170878702148c152b4  words
    d5f234f6bc1b72f8dc05542cfb1bb1ee57dc673c6f7fd9c15e37ac4d1f4c41bb  sharded-83.tsv
    9ca82d652e8c05bdb1ce96afbf54d6185578a3315ce9bb8d5ba264c683c5658f  parallel-veto83.json

## Replay

Complete the width-82 replay first. Its verified signed-coefficient bound through width 92 covers this run unchanged. Here resize its C++ tables by replacing the literal [83] with [84]. The following frontier generator refines the previous *disjoint* frontier; the earlier exact integral compatibility rule decides all children, while previous shard size only chooses split depths and execution order. Run the scanner at width 83 on each prefix, concatenate in the lexicographic order of words, and split into eight chunks as before. The old linked verifier should emit the reported JSON including its open entries rather than aborting on a nonempty list. Canonical aggregate serialization uses sorted recursive keys, compact comma/colon separators and no final newline. The actual job resumed interrupted shards only after their last complete ordered row.

~~~python
from pathlib import Path
from collections import defaultdict
V=(32*3**20+92064214136)*pow(14755320499*16,-1,3**25)%(3**25)
counts={p.stem:sum(1 for x in p.open('rb')) for p in Path('../inverse82/shards').glob('*.tsv')}
initial=Path('../inverse82/words').read_text().splitlines()
def step(w,h,c):
 y=2*c
 yield w+'0',h,y
 if h>=25 or (y-3**h+27*2**(len(w)+1)*V)%3**(h+1)==0: yield w+'1',h+1,y-3**h
def state(w):
 h,c=0,-14
 for b in w[1:]:
  c*=2
  if b=='1':
   c-=3**h;h+=1
 return w,h,c
out=[]
for w in initial:
 count=counts[w]
 extra=8 if count>=80000 else 6 if count>=8000 else 4 if count>=2000 else 0
 sh=[state(w)]
 for _ in range(extra): sh=[k for s in sh for k in step(*s)]
 out.extend((x,count/max(1,len(sh))) for x,_,_ in sh)
assert len({w for w,s in out})==len(out)
out.sort()
assert all(not b.startswith(a) for (a,_),(b,_) in zip(out,out[1:]))
Path('words').write_text(''.join(w+'\n' for w,s in out))
Path('priority').write_text(''.join(w+'\n' for w,s in sorted(out,key=lambda t:(-t[1],t[0]))))
print('frontier',len(out),flush=True)
~~~

~~~python
import hashlib,pathlib,collections
N=83;D=16;g=3;A=3**g;d=7
K=3**25; v=((32*3**20+92064214136)*pow(14755320499*16,-1,K))%K
stats=collections.Counter()
path=pathlib.Path('sharded-83.tsv')
old=-1
with path.open() as f:
 for line in f:
  j,L,h,c,ca,co,w=map(int,line.split())
  assert (j,L)==(4,N) and old<w<2**82;old=w
  cc,hh=-14,0
  for m in range(81,-1,-1):
   cc*=2
   if w>>m&1:
    cc-=3**hh; hh+=1
    if hh<=25: assert (cc+27*2**(83-m)*v)%3**hh==0
  assert (h,c,ca,co)==(hh,cc,27*(2**83+3**hh),cc-7*3**hh)
  assert 27*2**83<16*3**h
  stats[h]+=1
print(sum(stats.values()),dict(sorted(stats.items())),hashlib.sha256(path.read_bytes()).hexdigest())
~~~

The next two lines are the remaining words and the linked argument ledger, recorded as frontier83-residual.jsonl. Its phase rows are the outputs of v_classes in the pinned verifier above. The final short check uses the full group, with no optional heuristic prime search.

~~~jsonl
{"t":[4,83,54,"-1013430850948736385620396616","00111000111111100001101101101101101011110001011100111011011111111111111011001111000",7,"1831170876118841513377068579","-1420479009970016803453127799"],"F":"13728288102598653089084762463260389296","A":"51079184371333440088275164418915489432","B":"-166768661208745275374069499403009994472","x":"170884336048798","Q":"617673396283947","phase":[["253047220945813","411782264189298"],["47156088851164","411782264189298"]],"compatible":[["253047220945813","411782264189298","4920977179","23573"],["253047220945813","411782264189298","4920977179","89109"],["253047220945813","411782264189298","5666050279","23573"],["253047220945813","411782264189298","5666050279","89109"],["47156088851164","411782264189298","13043710528","64920"],["47156088851164","411782264189298","13043710528","130456"],["47156088851164","411782264189298","12298637428","64920"],["47156088851164","411782264189298","12298637428","130456"]]}
{"t":[4,83,54,"-329661329354970509162689425","00111010111111000000100011010110111010111101011101011111111111110101101101011010111",7,"1831170876118841513377068579","-736709488376250926995420608"],"F":"13728288102598653089084762463260389296","A":"51079184371333440088275164418915489432","B":"-5340846191722606774019764652577861528","x":"182546676450940","Q":"617673396283947","phase":[["50968428116251","411782264189298"],["256859560210900","411782264189298"]],"compatible":[["50968428116251","411782264189298","4920977179","23573"],["50968428116251","411782264189298","4920977179","89109"],["50968428116251","411782264189298","5666050279","23573"],["50968428116251","411782264189298","5666050279","89109"],["256859560210900","411782264189298","13043710528","64920"],["256859560210900","411782264189298","13043710528","130456"],["256859560210900","411782264189298","12298637428","64920"],["256859560210900","411782264189298","12298637428","130456"]]}
~~~

~~~python
import json, math
from pathlib import Path
for i,(p,d) in enumerate([(82241,82242),(139969,139968)]):
 r=json.loads(Path('frontier83-residual.jsonl').read_text().splitlines()[i])
 assert all(p%j for j in range(2,math.isqrt(p)+1))
 assert d==p-(1 if pow(6,(p-1)//2,p)==1 else -1)
 N=14755320498
 E=[4920977179,13043710528,5666050279,12298637428]
 S=[23573,64920,89109,130456]
 H=[(int(s),int(m)) for s,m in r['phase']]
 F,A,B=map(int,[r['F'],r['A'],r['B']]); a,b=1,1
 out=[]
 for e in range(d):
  if any(all((v-w)%math.gcd(k,l)==0 for j,(v,k) in enumerate(q) for w,l in q[j+1:])
      for s,m in H for z in E for f in S
      for q in [[(e,d),(s,m),(z,N),(f,131072)]]):
   h=F*(A*b*b+B)%p
   assert h and pow(h,(p-1)//2,p)==p-1
   out.append((e,h))
  a,b=(5*a+12*b)%p,(2*a+5*b)%p
 assert (a,b)==(1,1)
 print(i,p,d,out)
~~~
