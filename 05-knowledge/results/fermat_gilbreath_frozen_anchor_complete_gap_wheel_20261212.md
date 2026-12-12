# The frozen Gilbreath anchor admits a complete small-prime gap wheel

The [common frozen depth-158 anchor](https://github.com/eliottcassidy2000/math/commit/3d3b43bdbe0ef3f4a83b9aca5c96f70ebde20cf7) is excluded through 10^42 as a run of actual primes, improved to [10^46 in both orientations by Erdős](https://github.com/eliottcassidy2000/math/commit/6a2de768eac4be169f6421c2b2d73dddd6bc4fe0). The complementary finite question is whether a single CRT progression can **force every intervening site composite** while leaving all 160 designated sites locally admissible. Yes: all primes up to 271 suffice, and no primes up to 263 suffice. An independent binary-integer model reports 269 infeasible; the short integer certificate in this note certifies the lower bound only through 263. This is a statement about a wheel, not about producing actual primes; a larger start with all designated sites prime is still unknown.

## Cover criterion

Use doubled physical coordinates: the actual offsets are 2a, where a ranges over the partial sums A of the half-gap word (including zero). The span in half-gap units is 880. Start at an odd integer t. Odd physical offsets are then composite by 2, except below the trivial small-start range. For any odd prime p the choice h=−t/2 mod p rules out every half-offset congruent to h. To preserve the marked sites we must choose h outside A mod p. Conversely, any compatible list of such choices has a common odd start class by CRT. Reversal sends each chosen h to 880−h mod p, so the same cutoff question holds in either orientation. Thus a complete wheel is exactly a cover of the 721 unmarked even positions by at most one allowed residue per odd prime.

The primes with only one choice (through 61) cover 636 positions in their union. Number the remaining 85 in increasing half-offset order. For any nonnegative site weights w, the sum of per-prime largest allowed residue weights must be at least the total site weight if a cover exists. The integer certificate below gives total 85,003 and sum of maxima 84,715 at cutoff 263. It proves impossibility without trusting any optimization solver.

The second certificate lists one residue choice for each nonforced prime through 271. The replay reconstructs the CRT class, then tests each of the 1,761 physical sites against the full wheel. Every unmarked site is hit and no marked site is hit.

## Consequence and limit

For a start greater than 271 in that class, the unmarked integers are composite. The 160 affine forms Rk+y+2a (a in A) remain an admissible tuple: for primes dividing R all those residues are nonzero by construction, and at any other prime R is invertible, so the original admissibility test applies. The original admissibility is a finite check (primes greater than the number of marks cannot be fully blocked). Dickson's prime-tuple conjecture would therefore give infinitely many *consecutive* realizations of this anchor in the one progression. This conditional argument neither lowers nor contradicts the bounded exclusion, nor does it guarantee a realization of any particular height-six extension of the anchor.

## Replay (Node.js)

```js
const w="199989972375679965996735633769516951635967594951695967534575457365996159637563156931632993732765315367398933495187512129975949873357275187572135457923934957879",o=[0];for(const x of w)o.push(o.at(-1)+Number(x));const W=o.at(-1),prime=[];
for(let x=2;x<=W;x++)if(prime.every(p=>x%p))prime.push(x);
const marks=new Set(o), U=Array.from({length:W+1},(_,i)=>i).filter(i=>!marks.has(i));
const C=prime.filter(p=>p!==2).map(p=>{const seen=new Set(o.map(x=>x%p));let opts=[];for(let a=0;a<p;a++)if(!seen.has(a))opts.push([a,U.filter(x=>x%p===a)]);return {p,opts};});
const forced=new Set(C.filter(z=>z.opts.length===1).flatMap(z=>z.opts[0][1]));
if(C.some(({p,opts})=>p<=o.length&&!opts.length))throw Error("anchor is not admissible");
const left=U.filter(x=>!forced.has(x));
const small=C.filter(z=>z.opts.length>1).map(({p,opts})=>({p,opts:opts.map(([r,t])=>[r,t.filter(x=>!forced.has(x))]).filter(x=>x[1].length)}));

const weights=[1079,672,1174,1626,1218,516,477,769,745,988,845,1563,912,1515,1294,1411,788,1035,1551,1150,784,1038,1288,586,1264,1362,1738,1098,978,892,1532,1340,1085,1803,1117,1423,1037,1210,654,213,1200,1515,1230,1639,543,1077,1029,524,1797,1259,866,138,0,1278,922,743,684,1043,1002,1173,1394,948,574,821,602,970,679,923,1262,552,693,227,904,1173,1229,455,491,933,1822,772,878,1343,975,364,587];
const pick=new Map([[67,23],[71,18],[73,23],[79,31],[83,62],[89,60],[97,93],[101,26],[103,79],[107,26],[109,7],[113,108],[127,58],[131,55],[137,87],[139,24],[149,123],[151,24],[157,16],[163,92],[167,37],[173,117],[179,97],[181,141],[191,21],[193,121],[197,4],[199,59],[211,166],[223,30],[227,3],[229,208],[233,40],[239,107],[241,72],[251,130],[257,75],[263,49],[269,106],[271,135]]);
const index=new Map(left.map((x,i)=>[x,i]));
const weight=weights.reduce((a,b)=>a+b,0);
const cap=small.filter(x=>x.p<=263).reduce((n,{opts})=>n+Math.max(0,...opts.map(([_,t])=>t.reduce((a,x)=>a+weights[index.get(x)],0))),0);
if(left.length!==weights.length || weight!==85003 || cap!==84715)throw Error("dual");
let y=1n,R=2n;
const withP=[];
for(const {p,opts} of C.filter(z=>z.p<=271)){
 if(opts.length===1)pick.set(p,opts[0][0]);
 const h=pick.get(p);
 if(h===undefined||!opts.some(([r])=>r===h))throw Error("bad phase");
 const res=(p-2*h%p)%p, q=BigInt(p);
 while(y%q!==BigInt(res))y+=R;
 R*=q;
 withP.push(p);
}
for(let x=0;x<=2*W;x++){
 const hit=withP.some(p=>(y+BigInt(x))%BigInt(p)===0n)||(y+BigInt(x))%2n===0n;
 if(hit===(x%2===0&&marks.has(x/2)))throw Error("bad wheel at "+x);
}
console.log({W,sites:o.length,U:U.length,forced:forced.size,left:left.length,weight,cap,y:String(y),R:String(R)});
```

## Further cutoff check at 269

The exact Boolean problem at 269 has 1,125 allowed residue variables in 39 nonforced prime groups and 85 site constraints. Assert at most one variable per prime and the disjunction of all eligible variables per uncovered site. A binary model of these same constraints returned infeasible under HiGHS. This is a computational check, not used by the solver-free bracket above. The following independent Boolean instance generator accepts the literal word in the JavaScript replay and can emit SMT-LIB for exact replay.

```python
from collections import defaultdict
import sys
cap=int(sys.argv[1])
A=[0]
for c in "199989972375679965996735633769516951635967594951695967534575457365996159637563156931632993732765315367398933495187512129975949873357275187572135457923934957879": A.append(A[-1]+int(c))
W=A[-1]
P=[p for p in range(3,cap+1,2) if all(p%d for d in range(3,int(p**.5)+1,2))]
U=set(range(W+1))-set(A); bank={}
for p in P:
 H=set(range(p))-{a%p for a in A}
 assert H
 if len(H)==1: U={x for x in U if x%p not in H}
 else:bank[p]=H
S=['(set-logic QF_FD)']
site=defaultdict(list)
for p,H in bank.items():
 V=[]
 for r in sorted(H):
  hits=[x for x in U if x%p==r]
  if not hits:continue
  v=f'b{p}_{r}';V.append(v);S.append(f'(declare-const {v} Bool)')
  for x in hits:site[x].append(v)
 if len(V)>1:S.append('(assert ((_ at-most 1) '+' '.join(V)+'))')
for x in sorted(U):
 S.append('(assert (or '+' '.join(site[x])+'))')
S.append('(check-sat)')
s='\n'.join(S)
print(s)
```
