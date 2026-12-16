# The cap-eight self-guards have an exact one-erasure backup cost

The [six cap-eight extremizers](https://github.com/eliottcassidy2000/math/blob/895ba0cf7955d91e13cfff5edd2a602f886d9796/research/gilbreath-gap-eight-six-extremizers-and-sharp-wheel-spacing.md) have 41 marked offsets and diameter 188. Take their forced address mod 23#, and parity as supplied. A parity-free even omitted site in [−8,196] must be certified composite either inside the run or in the eight-integer collars at both ends. Start high enough that divisibility by a reported guard prime implies compositeness. The [minimum six-prime bank](https://github.com/eliottcassidy2000/math/blob/cd6ae64530745568e7a6b9510378dbdca6830cd7/research/gilbreath-gap-eight-minimum-self-guard-banks.md) assumes that no guard-prime report is erased. Here an erasure means the certificate cannot use that odd prime; actual primality is not changed.

**Results.** In published template order, the minimum numbers of additional CRT primes required for a certificate surviving any one odd-prime erasure are **17,18,17,17,18,17**, even when all eight old odd primes are retained. Without new restrictions on the start, the best possible numbers of *uncertified* even sites after one erasure are **14,14,13,13,14,14**, and require all eight. The original common six-prime bank has the least prime product, 285285; using the least-product seven-prime bank with best worst erasure adds 17. Parity is not subject to the erasure.

## Why only private sites need a backup

At a forced address, each omitted even site has a known mask of odd divisors ≤23. Survival of one erasure is exactly multiplicity at least two. Therefore keep all old primes for the augmentation question, and form U of the sites whose old mask has size one. All other sites already survive. These private-site counts, in template order, are 25,25,26,26,25,25. Some old prime has at least 13 private sites in every template, so no subset of the old bank can be robust. For the separate question of how many sites might lose certification using only 6, 7 or 8 old primes, enumerate subsets which cover every site before erasure. For each erasure count the sites left with no chosen witness; the maximum of those counts is the loss. Minimum total-product and minimum-erasure choices come directly from the 256 subsets. The six-prime optimum worst-loss sequence is 16,17,16,16,17,16; seven gives 15,15,14,14,15,15; all eight gives 14,14,13,13,14,14.

## Minimum number of new primes

At an additional p>23 choose one class r mod p that contains no marked offset, and prescribe the start as −r mod p. Every private site of residue r gets a second divisor. This preserves local admissibility of all 41 marked forms. If p exceeds 204, it cannot cover two sites in [−8,196]; moreover all sites are even, so any p covering two divides their difference with even quotient, giving p≤102. An arbitrarily large fresh prime is always available for a singleton because it cannot identify a marked offset with the private one. Thus keep only groups of at least two private sites for the small-prime optimization. For any selection of such groups, at most one per prime, the total cost after singleton completion is

    |U| − (size of the union of selected groups − number of selected groups).

Maximize the bracket by the finite replay. In a fixed prime order, a group that adds at most one new site can be dropped without reducing the final bracket: those later groups still work, and the most the union loses is one. This proves validity of the enumeration pruning, not merely an observed greedy match. The best savings for the six templates are 8,7,9,9,7,8, proving the displayed backup costs. For instance the first template uses seven shared backup primes for 15 sites and ten fresh singleton primes for the remaining ten. The seven groups are 29:{76,134,192}, 43:{80,166}, 53:{22,128}, 61:{38,160}, 71:{54,196}, 73:{−2,144}, 83:{14,180}. Their residues can all be independently imposed by CRT.

If the selected marked forms ever translate to primes in that stricter progression, these are robust certificates of both consecutiveness and maximality, even with one specified odd prime unavailable. The existence of such translated primes is still conditional on Dickson. This is a cost of **extra restrictions on the start**, not a claim that the optional divisors are automatic or that the run has been observed.

## Transfer ledger

- [Noisy CRT sign multicover](https://github.com/eliottcassidy2000/math/blob/da8a7aef8907bddd0151c92ea8406e793e9f6316/research/gilbreath-wheel-sign-recovery-one-lie-and-upgrade-budget.md) separates coverage from surviving erased evidence; here duplication attaches to named skipped sites.
- [Matched Ferrers cuts](https://github.com/eliottcassidy2000/absolute-shtuka/blob/3ae21655ad12a79287af77a18982f6cda1638f56/sources/project11-raw-ferrers-residue-crt-splitting.md) motivate keeping one common residue per prime before combining places; buying multiple incompatible local groups at the same prime is forbidden.
- [Bridge charge-mask compression](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/coherence-vs-cost/bridge-set-cover-single-charge-compression.md) motivates peeling off the already safe constraints and using one exact cheap repair per remaining singleton, rather than factoring a product of all potential guards.

The result does not bound the wall at 2 or change the pointwise ceiling. It prices a genuinely different physical certificate from a cutoff on the largest prime.

## Exact replay

```javascript
const P=[3,5,7,11,13,17,19,23],X=[133257821,203708201,74549171,148543511,19384481,89834861];
function work(T){
 let all=[];
 for(let i=0;i<T.length;i++){
  let w=new Set(T[i]),O=Array.from({length:103},(_,j)=>2*j-8).filter(t=>!w.has(t)),v=O.map(t=>P.reduce((a,p,j)=>a+(((X[i]+t)%p===0)?2**j:0),0));
  let sols=[],worst=Infinity,bs=[],sizes={};
  for(let b=0;b<256;b++){
   const bank=P.filter((_,j)=>(b>>j)&1),q=bank.reduce((a,p)=>a*p,1);
   if(!v.every(s=>s&b))continue;sols.push([q,bank]);
   let M=0;
   for(let j=0;j<8;j++)if((b>>j)&1)M=Math.max(M,v.filter(s=>!(s&(b^(1<<j)))).length);
   if(bank.length&&M<worst){worst=M;bs=[];}
   if(bank.length&&M===worst)bs.push([bank.length,q,bank]); let r=sizes[bank.length];if(!r||M<r[0]||M===r[0]&&q<r[1])sizes[bank.length]=[M,q,bank];
  }
  const unique=P.map((p,j)=>O.filter((t,k)=>v[k]===1<<j));
  sols.sort((a,b)=>a[0]-b[0]);bs.sort((a,b)=>a[0]-b[0]||a[1]-b[1]);
  all.push([sols[0],unique.map(a=>a.length),worst,bs[0],sizes]);
 }
 return all;
}
function primes(n){let a=[];for(let p=2;p<=n;p++)if(!a.some(q=>p%q===0))a.push(p);return a;}
function augmentation(T){
 const X=[133257821,203708201,74549171,148543511,19384481,89834861],P=[3,5,7,11,13,17,19,23];
 return T.map((w,h)=>{
  const B=new Set(w),O=Array.from({length:103},(_,j)=>2*j-8).filter(t=>!B.has(t));
  const U=O.filter(t=>P.filter(p=>(X[h]+t)%p===0).length===1);
  const G=[];for(const p of primes(204).filter(q=>q>23)){
   const r=x=>((x%p)+p)%p,S=new Set(w.map(r)),m=new Map();
   U.forEach((t,i)=>{let j=r(t);if(!S.has(j))m.set(j,(m.get(j)||0n)|(1n<<BigInt(i)))});
   const groups=[...m].filter(([r,b])=>b&(b-1n));if(groups.length)G.push([p,groups]);
  }
  function pop(a){let n=0;while(a){n++;a&=a-1n;}return n;}
  let max=0,seen=0,ans=[];
  function visit(i,u,c,A){
   if(i===G.length){seen++;let s=pop(u)-c;if(s>max){max=s;ans=A;}return;}
   visit(i+1,u,c,A);
   for(const [r,b] of G[i][1])if(pop(b&~u)>=2)visit(i+1,u|b,c+1,[...A,[G[i][0],r,U.filter((_,j)=>b>>BigInt(j)&1n)]]);
  }
  visit(0,0n,0,[]);
  return {n:U.length,groups:G.map(([p,g])=>[p,g.length]),seen,max,need:U.length-max,ans};
 });
}
const T=[[0,2,6,8,12,20,26,30,32,36,42,48,50,56,60,68,72,78,86,90,92,98,102,110,116,120,126,132,138,140,146,152,156,158,162,168,170,176,182,186,188],[0,2,6,8,12,20,26,30,32,36,42,48,50,56,60,68,72,78,86,92,98,102,110,116,120,126,132,138,140,146,152,156,158,162,168,170,176,180,182,186,188],[0,2,6,12,20,26,30,32,36,42,48,50,56,60,68,72,78,86,90,92,98,102,110,116,120,126,132,138,140,146,152,156,158,162,168,170,176,180,182,186,188],[0,2,6,8,12,18,20,26,30,32,36,42,48,50,56,62,68,72,78,86,90,96,98,102,110,116,120,128,132,138,140,146,152,156,158,162,168,176,182,186,188],[0,2,6,8,12,18,20,26,30,32,36,42,48,50,56,62,68,72,78,86,90,96,102,110,116,120,128,132,138,140,146,152,156,158,162,168,176,180,182,186,188],[0,2,6,12,18,20,26,30,32,36,42,48,50,56,62,68,72,78,86,90,96,98,102,110,116,120,128,132,138,140,146,152,156,158,162,168,176,180,182,186,188]];
const a=work(T), b=augmentation(T);
if(a.map(x=>x[2]).join()!=='14,14,13,13,14,14'||a.some(x=>x[0][0]!==285285))throw Error('old bank');
if(b.map(x=>x.need).join()!=='17,18,17,17,18,17')throw Error('new primes');
console.log(a,b);
```
