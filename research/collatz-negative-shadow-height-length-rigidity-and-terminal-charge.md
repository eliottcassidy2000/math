# The negative shadow's height/length ordering through four million odd steps

The [first-spill optimization](https://github.com/eliottcassidy2000/math/blob/a7ab8a1fe0b38553e66cd0b6ef25a915e6d0f750/research/collatz-first-spill-exact-odd-budget-negative-tree-optimization.md) turns the asymptotic problem into the minimum inverse height from 2 on the minus rail after a prescribed odd depth. The [marked terminal charge](https://github.com/eliottcassidy2000/math/blob/04f8a28113b46040405e08baa3d7988814287065/research/collatz-first-spill-exact-conditioned-ternary-reserve-budget.md) asks whether a length minimizer can avoid an extra even step. These are different questions.

**Height/length rigidity.** For every odd depth h≤4,000,000, among all inverse paths from magnitude 2 that stop at the h-th odd inversion, any path with fewer total shortcuts has strictly smaller terminal height than any path with more total shortcuts. This is a global-in-height bounded-depth theorem: the endpoint of a hypothetical competitor need not lie in the finite census. In particular the smallest terminal height always realizes the least length in this range, but a least-length tie may have several different terminal digits.

**Exact terminal census.** With endpoints through 2^22 we certify all shortest endpoint fibers at each depth 1 through 155, plus depths 157, 158, 159, 160, 163, 165, 192, 193, 194. Of these 164 fibers, 48 have their smallest-height member congruent to 1 modulo 3, but in 20 of those cases a tied shortest uncharged endpoint exists. Only 28 of the 164 force a one-step surcharge. The two optimizations must not be conflated. This is a finite census, not a frequency claim at infinity.

## Use the named tree to bound the distortion by less than two

For an inverse route write X_0=2 and X_i=(2^a_i X_(i−1)+1)/3, where each a_i≥1 is the number of shortcuts in that inverse packet. For L=Σa_i,

    X_h = (2·2^L / 3^h) · K_h,
    K_h = ∏_(0≤i<h) [1 + 1/(2^a_(i+1) X_i)].

We bound K_h using *minimum heights at each odd depth and on each of the two extendable residue sheets*. At depth zero the smallest a is two, so the first factor is ≤9/8. For i≥1, define M_(i,r) for r=1,2 as the least positive odd height of residue r whose forward minus-shortcut orbit first hits 2 at odd depth i; replace a missing or out-of-census minimum by U+1 where U=2^22. This replacement is always a lower bound on any eligible actual height, even outside the census. An intermediate height on a path with a next odd inverse must be a ternary unit. For residue 1 its next exponent is odd and at least one; for residue 2 its next exponent is even and at least two. Its next factor is therefore ≤1+1/d_i where

    d_i = min(2M_(i,1),4M_(i,2)).

The successful finite forward scan has 687,192 odd hits and finds no hit under the height cap beyond depth 195. The product (9/8)∏_(i=1)^195(1+1/d_i) is **strictly less than 49/40**, by exact integer comparison. (Its approximate value is 1.22423523.) The out-of-cap tail at every later depth has d_i≥2(U+1). Even allowing 4,000,000 such factors costs less than exp(12/25), and the elementary Taylor-plus-geometric estimate in the replay gives exp(12/25)<80/49. Thus 1≤K_h<2 throughout the asserted range. One added shortcut doubles the bare factor 2^L, so the height intervals for different L at fixed h are disjoint in their correct order.

The scan is not being substituted for a worst-case assertion about arbitrary endpoints. It supplies lower bounds at every odd depth within a fixed height range, and the explicit harmonic tail supplies the statement for all other endpoints through the marked depth. In particular none of this requires a finite cutoff on how high a competing route may go.

## The charges in the exact census

The same K bound at a particular depth lets us certify the entire set of shortest endpoints: if the shortest candidate in the box has length L and 2·2^L K_upper/3^h≤U, then all hypothetical ties and shorter endpoints are in the box. Record lengths separately on residues 0,1,2. An all-charged optimum has E=L+1; an uncharged optimum has E=L, by the [conditioned formula](https://github.com/eliottcassidy2000/math/blob/04f8a28113b46040405e08baa3d7988814287065/research/collatz-first-spill-exact-conditioned-ternary-reserve-budget.md). Elementary additional control: whenever the terminal mark is 1, adding two to its last inverse exponent changes N to 4N−1, which is 0 modulo 3. Thus an uncharged endpoint always exists by L+2, though it may already occur at L or L+1.

For odd h≥19 among the certified fibers, the forced charges are at

    h = 65,73,89,111,129,131,133,135,145,147,159.

With fixed v₃(m)=0, these correspond to k=(h+1)/2. At k=33 and 37 the one extra even shadow slot costs **two** further positive odd inversions. The exact eventual odd budgets there are 96 and 107. At k=80 the charge raises the budget from 215 to 217. The table below prints the full list. These are eventual budgets in the named spill families, not claims about every smaller value of the free parameter. The finite census finds no mismatch between the minimum height and existence of a shortest path, as the longer rigidity proof predicts.

## A dimension version of the uniform entropy barrier

The [uniform counting barrier](https://github.com/eliottcassidy2000/math/blob/5b262fab246d4d8ba12cfe464156ed2080afd503/research/collatz-negative-shadow-uniform-entropy-obstruction.md) admits a useful marked-root formulation. In the ternary unit space, each positive exponent word of length h and sum ≤λh specifies a single cylinder modulo 3^h, with at most two terminal-unit refinements modulo 3^(h+1). There are binom(floor(λh),h) exponent words. Thus the 3-adic Hausdorff dimension of the set of starting units that admit such a word at infinitely many depths is at most

    [λ log λ − (λ−1)log(λ−1)] / log 3,

capped at one. Indeed for s larger than the displayed bound the sum, over h, of counts times diameter^s converges by Stirling, so the tail covers have s-content tending to zero. At the height-neutral rate λ=log₂3, the bound is **exactly H₂(log₃2)**, the entropy exponent from the [forward signed-orbit occupancy bound](https://github.com/eliottcassidy2000/math/blob/73e5d710150f2e73e0a02d6fc51a770d388cd32e/research/collatz-critical-log-occupancy-endpoint.md). Allowing an o(h) extra cost leaves the same upper bound by intersecting the λ+ε limsup sets. This does not settle whether the named start 2 belongs to that thin set. It isolates the difference between an exceptional fixed root and any proof that tries to make a neutral-cost policy uniform.

## Exact replay

The forward scan checks integer safety, detects any cycles encountered and records the first arrival at 2. Both minimizing height and shortest length are exact forward-path quantities. The finite product and exponential-tail inequality use BigInts. For example the output includes h=155 with (L,N)=(265,1360785).

```js

function census(U){
 const state=new Uint8Array(U+1),steps=new Uint16Array(U+1),odds=new Uint16Array(U+1),outside=new Map();
 state[1]=1;state[2]=2;
 const get=x=>x<=U?(state[x]?[state[x],steps[x],odds[x]]:null):outside.get(x);
 const put=(x,t,l,h)=>{if(x<=U){state[x]=t;steps[x]=l;odds[x]=h;}
   else outside.set(x,[t,l,h]);};
 let rings=[];
 for(let n=3;n<=U;n++){
  if(state[n])continue;
  let x=n,path=[],here=new Set(),q;
  while(!(q=get(x))){
   if(here.has(x)){q=[1,0,0];rings.push(x);break;}
   if(!Number.isSafeInteger(3*x-1))throw Error("unsafe");
   here.add(x);path.push(x);x=x%2?(3*x-1)/2:x/2;
  }
  let [t,l,h]=q;
  for(let i=path.length-1;i>=0;i--){
   if(t===2){l++;h+=path[i]%2;if(l>=65536)throw Error("storage");}
   put(path[i],t,l,h);
  }
 }
 let N=[],L=[],w=[],byResidue=[],heights=[],nb=0;
 for(let n=3;n<=U;n+=2)if(state[n]===2){
  const h=odds[n],l=steps[n];nb++;
  if(N[h]===undefined)N[h]=n;const A=byResidue[h]??(byResidue[h]=[65535,65535,65535]);A[n%3]=Math.min(A[n%3],l); const Q=heights[h]??(heights[h]=[U+1,U+1,U+1]);Q[n%3]=Math.min(Q[n%3],n);
  if(L[h]===undefined||l<L[h]){L[h]=l;w[h]=n;}
 }
 let p=9n,q=8n,cert=[],cert1=[];
 for(let h=1;h<L.length;h++){
  if(L[h]!==undefined&&2n**BigInt(L[h]+1)*p<=BigInt(U)*3n**BigInt(h)*q)cert.push(h);
  if(L[h]!==undefined&&2n**BigInt(L[h]+2)*p<=BigInt(U)*3n**BigInt(h)*q)cert1.push(h);
  const row=heights[h]??[U+1,U+1,U+1];const z=BigInt(Math.min(2*row[1],4*row[2]));p*=z+1n;q*=z;
 }
 if(!(40n*p<49n*q))throw Error("front product");
 return {U,nb,rings,N,L,w,cert,cert1,byResidue,maxLocalDepth:heights.length-1,upper:Number(p.toString().slice(0,14))/Number(q.toString().slice(0,14))*10**(p.toString().length-q.toString().length),all:rings};
}
const r=census(2**22);
if(BigInt(4_000_000)*25n>=12n*2n*BigInt(r.U+1))throw Error("tail exponent");
function mul([a,b],[c,d]){return [a*c,b*d];}
function add([a,b],[c,d]){return [a*d+b*c,b*d];}
let sum=[1n,1n],t=[1n,1n],x=[12n,25n];
for(let i=1n;i<=4n;i++){t=mul(t,[12n,25n*i]);sum=add(sum,t);}
const tail=mul(t,[12n*150n,125n*138n]);
const [ap,aq]=add(sum,tail);if(49n*ap>=80n*aq)throw Error("tail bound");
const H=r.cert.findIndex((v,i)=>v!==i+1);const front=H<0?r.cert.length:H;const only=r.cert.filter(h=>Math.min(r.byResidue[h][0],r.byResidue[h][2])>r.L[h]); 
const wfirst=r.cert.filter(h=>r.w[h]%3===1); 
function D(k,v,E){let d=0;while(2n**BigInt(E+d)>=8n**BigInt(k)*3n**BigInt(v+d))d++;return d;}
console.log(only.filter(h=>h%2&&h>=19).map(h=>{let k=(h+1)/2,L=r.L[h],A=D(k,0,L),B=D(k,0,L+1);return [h,k,L,r.N[h],A,B,2*k+B];}));
console.log({front, spots:r.cert.filter(h=>h>front),only,wfirst,oddOnly:only.filter(h=>h%2&&h>=19),lasts:r.cert.slice(-16).map(h=>[h,r.L[h],r.N[h]]),mismatch:r.cert.filter(h=>r.N[h]!==r.w[h]),nb:r.nb,upper:r.upper,maxLocalDepth:r.maxLocalDepth,canAvoidAtPlusOne:only.filter(h=>Math.min(r.byResidue[h][0],r.byResidue[h][2])===r.L[h]+1),mustPayTwo:only.filter(h=>r.cert1.includes(h)&&Math.min(r.byResidue[h][0],r.byResidue[h][2])!==r.L[h]+1), noPlusOneCertificate:only.filter(h=>!r.cert1.includes(h))});

```
