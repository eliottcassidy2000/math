# Exact Hart multiplier transition for near-equal factors

The [square-root worst-case theorem](https://github.com/eliottcassidy2000/math/blob/471b3999f7d9810101824d73602acdef19ab4914/research/gilbreath_balanced_semiprime_worst_case_multiplier_square_root_barrier.md) bounds the first usable multiplier for balanced semiprimes. In its critical near-equal regime, the **first multiplier and its first two asymptotic terms** are determined by one parity-constrained change of factor split.

Take distinct odd primes q<r, let Δ=r−q, and allow J≥0 fixed extra centers after ceil(sqrt(kn)) in the integer square test for n=qr. Put L=J+1 and a=Δ/√q. Assume a stays in a compact positive interval as q→∞. The least multiplier producing a proper-gcd certificate is:
```
k*=1,                       if Δ < √(8Lq)+2L;
k*=v(v+2),                  otherwise,
```
for all sufficiently large q (uniform in the interval), where v is the smallest positive integer satisfying
```
(2q−vΔ)^2 < 8L[(v+1)q+vΔ/2] − 4L².
```
In the second branch, uniformly,
```
k* = 4q/a² − (16√L/a^(5/2)) q^(3/4) + O(q^(1/2)).
```
The change is a genuine jump from multiplier one to order √n; the requirement that the two factors have the same parity makes the first nontrivial split differ by **two**, not one. Neither the minimum formula nor the asymptotic tells a factorization algorithm how to recover q,r from n.

## Split and parity, keeping the actual center

For the winning scale it suffices to consider k<q. Indeed, if the first branch fails, a≥√(8L)+o(1). Choose v nearest to 2q/Δ and u=v+2. Then k=uv=(4/a²+o(1))q<q, and the midpoint M=((v+2)q+vr)/2 is integral. Its difference from √(kn) is O(q^(−1/2)): the split discrepancy is O(Δ)=O(√q) and M is of order q^(3/2). This gives an allowed witness. Since k<q<r, any proper-gcd certificate splits the distinct primes between the two factors of kn, so they have the form uq and vr with u v=k. An integer difference of squares requires u and v to have the same parity. The midpoint M passes exactly when M−√(kn)<L, since kn is nonsquare and M is integral. For these large q, M>L and squaring equivalently gives
```
(uq−vr)^2 < 8LM−4L².
```

If u=v, the first allowed center is governed by u times the unscaled midpoint excess, so if multiplier one fails then all equal splits fail. That unscaled excess is (√r−√q)²/2, giving the exact first-branch boundary.

Otherwise let t=u−v. Since k≲q and both factors are bounded by twice M, the passing condition gives u,v=O(√q) and |tq−vΔ|=O(q^(3/4)). Then t is bounded. If t≤−2 the discrepancy is at least 2q, impossible; by parity it must be a positive even integer. It follows that
```
v = (t/a)√q + O(q^(1/4)),   uv = (t²/a²)q + O(q^(3/4)).
```
Uniformly on a compact interval the t≥4 cases are separated from the constructed t=2 case by order q. Hence the minimum uses t=2. For that split the left side minus the right is a convex quadratic in v, and the first allowed v is the first integer strictly past its lower root.

## Expand the lower root

Write v=2√q/a−z q^(1/4). The left side divided by q^(3/2) is a²z². The right side divided by q^(3/2) is 16L/a+O(q^(−1/4)) when z is bounded. At the lower root z is therefore 4√L/a^(3/2)+O(q^(−1/4)); the root is simple and uniformly separated from zero. Selecting the first integer strictly past it changes v by at most one. Multiplying v(v+2) gives the stated result, including the size and sign of the first correction.

The archive perspectives are [square-sum endpoints](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/square-sum-endpoints/README.md), which keeps parity in physical roots; [shared height](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/shared-height/README.md), which requires the true center to satisfy the same archimedean constraint as the marked split; and [marked path and jets](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-path-jet-comparison/README.md), which motivates reading the first correction only once the correct branch has been identified. No claim is made that the full Gilbreath fold selects these products.

### Exact small replay

Across 486 prime pairs and offset budgets, direct enumeration of every smaller positive k matched the arithmetic two-branch prediction. These are arithmetic finite checks, not samples of fold-selected marks.
```js
const N=160000,sp=new Uint8Array(N);
for(let i=2;i*i<N;i++)if(!sp[i])for(let j=i*i;j<N;j+=i)sp[j]=1;
const gcd=(a,b)=>b?gcd(b,a%b):a;
function hit(q,r,k,J){
 const Z=q*r*k,b0=Math.ceil(Math.sqrt(Z));
 if(Z>Number.MAX_SAFE_INTEGER)throw Error("unsafe");
 for(let a=b0;a<=b0+J;a++){
  const d=a*a-Z,b=Math.floor(Math.sqrt(d));
  if(b*b!==d)continue;
  const g=gcd(a+b,q*r),h=gcd(a-b,q*r);
  if(g>1&&g<q*r||h>1&&h<q*r)return a;
 }
 return 0;
}
function pred(q,r,L){
 const D=r-q;
 if(D*D<4*L*(q+r)-4*L*L)return 1;
 for(let v=1;v<=Math.ceil(2*q/D)+1;v++){
  const M=(v+1)*q+v*D/2;
  if((2*q-v*D)**2<8*L*M-4*L*L)return v*(v+2);
 }
 throw Error("no valid two-step");
}
let total=0,near=[];
for(const [start,end] of [[10000,10200],[37000,37200],[90000,90100]])for(let q=start;q<end;q++)if(!sp[q])for(const J of [0,1,3])for(const c of [.93,1.03,1.2]){
  let r=q+Math.floor(c*Math.sqrt(8*(J+1)*q));while(sp[r])r++;
  if(r===q)throw Error("need distinct primes");
  const p=pred(q,r,J+1);let k=1;
  while(k<=p&&!hit(q,r,k,J))k++;
  if(k!==p)throw Error([q,r,J,p,k]);
  if(p>1&&near.length<9)near.push([q,r,J,p]);total++;
}
console.log({total,near});
```
