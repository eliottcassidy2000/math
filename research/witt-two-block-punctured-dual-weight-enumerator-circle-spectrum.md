# Every dual support count of a punctured two-block Hasse square

Let Q≥3 be a prime power, q=Q², and let D be any named subset of the affine field F_q of size n. Evaluate span{1,x,x^Q,x^(Q+1)} on D, and call its dual relation code K_D. Here support of a subspace means the union of its nonzero coordinate positions. The [first dual plateau](https://github.com/eliottcassidy2000/math/blob/eae52c89a98ece8ad0e2e074af21a760352fcd9d/research/witt-hasse-dual-weight-plateau-and-unique-subline-supports.md) and [supports just after the plateau](https://github.com/eliottcassidy2000/math/blob/6f5cd6102be9e60e085033d7a009c182d3c25211/research/riemann-witt-two-block-dual-supports-after-subline-plateau.md) describe extremal supports. Here a single histogram computes **all** counts at all support sizes and subspace dimensions, even on an arbitrary puncturing.

Let C range over the projective subfield lines (circles), including ones through infinity, and let h_C=|C∩D|. Write ρ_t=Σ_C binom(h_C,t) for t≥3. For j≥1 set
```
B_j(t) = ρ_t [t−3 choose j]_q + (binom(n,t)−ρ_t) [t−4 choose j]_q   (t≥4),
B_j(t) = 0                                                          (t≤3).
```
Here [a choose j]_q is the Gaussian binomial over F_q, taken to be zero for a<j. The number of j-dimensional subspaces of K_D of **exact** support size k is
```
N_(j,k) = Σ_(t≤k) (−1)^(k−t) binom(n−t,k−t) B_j(t).
```
This is an explicit evaluation of the usual matroid/weight enumerator relation; see [Johnsen, Roksvold and Verdure](https://arxiv.org/abs/1311.6291) for the general perspective. The special reduction here is to the **unlabelled circle-intersection histogram**, not just the largest intersection.

## Why the histogram suffices, and what it forgets

Any three distinct evaluation points are independent. Any larger set has rank 3 precisely when it lies on a circle, by the [four-point cross-ratio test](https://github.com/eliottcassidy2000/math/blob/9ef4079a4db3e7c080c5065349377e024d01fa6e/research/ramanujan-witt-two-block-four-pins-inversive-plane.md): choose a triple and use its unique circle. Distinct circles intersect in at most two points, so the sum ρ_t counts each contained subset once, and every other set of size at least four has rank 4. On a set T, the shortened relation kernel has dimension |T|−rank(T), hence contains exactly [|T|−rank(T) choose j]_q subspaces of dimension j. Summing over |T|=t gives B_j(t). Boolean-lattice inclusion–exclusion for the actual support S then gives the displayed formula; each t-set is inside exactly binom(n−t,k−t) k-sets.

In particular the entire Tutte polynomial of the punctured evaluation matroid is equivalent to this circle-intersection histogram (given Q). Rank counts recover ρ_t for every t≥4, and the lower four moments are determined by n: for t=0,1,2,3 they are respectively binom(n,t) times Q(Q²+1), Q(Q+1), Q+1 and 1. These are the elementary incidences of the subfield Steiner 3-design on Q²+1 points, obtained by counting triples through the specified t sites. Ordinary binomial inversion recovers the histogram. This equivalence is about counts, not the labels of the circles or a prescription for particular named sites.

## Coloop correction for actual support of the entire kernel

For k≥5, the number of rank-four k-sets whose entire shortened kernel has support *exactly* that k-set is
```
binom(n,k) − ρ_k − Σ_C binom(h_C,k−1)(n−h_C).
```
Indeed, a coordinate is absent from all relations iff deleting it drops rank. For rank-four sets this says that the k−1 other sites lie on a circle and the extra site is outside it. There cannot be two such missing coordinates: the two corresponding circles would share k−2≥3 sites and therefore coincide, a contradiction. Thus the last term counts each defective set once. This distinction survives arbitrary puncturing and includes rank-four kernels of dimensions other than the minimum-distance regime. Rank-three sets of size at least four have no such coloop.

For full affine D, ρ_t=Q(Q+1)binom(Q,t)+Q²(Q−1)binom(Q+1,t): affine lines through infinity have Q affine points, while the other circles have Q+1. The same formula for t=Q+2 explains the preceding near-plateau correction. At Q=4 the full code has 2,016 one-dimensional spaces of support five and 96,800 of support six, as well as 3,045,680 two-dimensional spaces of support seven. The previously known 7,480 dimension-two support-six kernels and 11,440 dimension-three support-seven kernels are recovered as checks. These are counts of subspaces, not merely counts of indexing sets.

## Archive routes

- [March Fibonacci/Fano Tutte archive](https://github.com/eliottcassidy2000/math/blob/86829f7d4168e7e56ef492bfd87c0093e182f640/05-knowledge/results/matroid_fibonacci_88.out) supplied the precedent for recovering rank data from named incidence classes. Here the carrier is a circle design, not the Fano matroid and not a tournament encoding of a global shtuka.
- [August punctured cubic profile](https://github.com/eliottcassidy2000/math/blob/05325117bd471a7afa65acad61d73afbe383d66a/01-canon/theorems/THM-3850-nonconstant-cubic-profile-irreducible-branch-puncture-formula.md) is a useful contrast: deleting a site can change information without changing a generic rank test. The exact correction here detects a coordinate forced to vanish.
- [December Pisano/Moore shore swap](https://github.com/eliottcassidy2000/math/blob/05c684ba42f53102337ca6a224b16557d622beef/05-knowledge/results/moore_pisano_shore_swap_20261202/README.md) distinguishes objects with matching coarse readouts from the data required to identify them. The present enumerator deliberately discards named-circle intersections, so it is not an isomorphism classifier.

## Replay

The checker discovers circles via finite-field evaluation, independently computes each subset rank, and compares direct subset Möbius inversion with the collapsed histogram formula at Q=3 and Q=4 on the full affine domains and several puncturings. It prints the first four dimensions where available.

```js
function test(Q){
 const q=Q*Q,full=(1<<q)-1, A=Array.from({length:q},(_,i)=>i);
 const mul=Q===4?(u,v)=>{let e=0;for(;v;v>>=1){if(v&1)e^=u;u<<=1;if(u&16)u^=19;}return e;}:
 (u,v)=>{let a=u%3,b=Math.floor(u/3),c=v%3,d=Math.floor(v/3);return (a*c+9-b*d)%3+3*((a*d+b*c)%3);};
 const sub=Q===4?(a,b)=>a^b:(a,b)=>(a%3+3-b%3)%3+3*((Math.floor(a/3)+3-Math.floor(b/3))%3);
 const pow=(x,d)=>{let a=1;while(d){if(d&1)a=mul(a,x);x=mul(x,x);d>>=1;}return a;};
 const columns=A.map(x=>[1,x,pow(x,Q),pow(x,Q+1)]);
 const rank=(S)=>{const piv=[];for(const a of S){
  const v=columns[a].slice();
  for(let i=0;i<4;i++)if(v[i]){
   if(!piv[i]){let k=pow(v[i],q-2);piv[i]=v.map(z=>mul(z,k));break;}
   const d=v[i];for(let j=i;j<4;j++)v[j]=sub(v[j],mul(d,piv[i][j]));
  }
 }return piv.filter(Boolean).length;};
 const C=(n,k)=>{if(k<0||k>n)return 0n;let a=1n;for(let i=1;i<=k;i++)a=a*BigInt(n-i+1)/BigInt(i);return a;};
 const choose=(n,k)=>{if(k<0||k>n)return 0n;let a=1n,b=1n,Q0=BigInt(q);for(let i=0;i<k;i++){a*=Q0**BigInt(n-i)-1n;b*=Q0**BigInt(k-i)-1n;}return a/b;};
 const pop=x=>{let k=0;while(x){x&=x-1;k++;}return k;},circ=new Set();
 for(let i=0;i<q;i++)for(let j=i+1;j<q;j++)for(let k=j+1;k<q;k++){
  let m=0;for(let x=0;x<q;x++)if(rank([i,j,k,x])===3)m|=1<<x;circ.add(m);
 }
 const domains=[full,full^3,full^19,full^1285,full^515];let ans=[];
 for(const D of domains){const U=A.filter(i=>D>>i&1), n=U.length, end=1<<n;
  const rr=new Uint8Array(end),cnt=new Array(n+1).fill(0n), c=[...circ].map(k=>pop(k&D));
  const rho=Array.from({length:n+1},(_,k)=>k<3?0n:c.reduce((s,t)=>s+C(t,k),0n));
  for(let s=0;s<end;s++){const T=U.filter((x,i)=>s>>i&1);rr[s]=rank(T);if(T.length>=3&&rr[s]===3)cnt[T.length]++;}
  if(String(rho)!==String(cnt))throw Error("rank histogram");
  let found=[];
  for(let j=1;j<=Math.min(4,n-rr[end-1]);j++){
   const F=Array.from({length:end},(_,i)=>choose(pop(i)-rr[i],j));
   for(let i=0;i<n;i++)for(let s=0;s<end;s++)if(s>>i&1)F[s]-=F[s^(1<<i)];
   const by=new Array(n+1).fill(0n);F.forEach((z,i)=>by[pop(i)]+=z);
   for(let k=0;k<=n;k++){
    let W=0n;for(let t=4;t<=k;t++)W+=(k-t)%2?-C(n-t,k-t)*(rho[t]*choose(t-3,j)+(C(n,t)-rho[t])*choose(t-4,j)):C(n-t,k-t)*(rho[t]*choose(t-3,j)+(C(n,t)-rho[t])*choose(t-4,j));
    if(W!==by[k])throw Error("weight count");
   }
   if(D===full)found.push(by.map(String));
  }
  if(D===full)ans=found;
 }
 return {Q,circles:circ.size,counts:ans};
}
console.log(JSON.stringify([test(3),test(4)]));
```
