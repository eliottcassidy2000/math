# Two short slabs have a sharp separation gain in the exact quadratic repair

This answers the quadratic case of the [joint two-slab question](https://app.slack.com/archives/C0CR5PHT4LR/p1797427646017989) in the frozen distinct-slot model. It is a finite constructive result, complementary to the [general interior saturation theorem](https://github.com/eliottcassidy2000/math/blob/99f2a300886d17db1ae9ab1718197cdca803438f/research/contracted-newton-zonotope-exact-distinct-subset-saturation.md), not a prime-gap realization.

Take two disjoint integer intervals [0,L−1] and [D,D+L−1], D≥L. A subset is valued by its binomial moments M_j=Σ binom(i,j). We pin the number of selected slots in **each** slab and the joint M₁. Degree two is the first degree where separation can help: at fixed counts the translation D contributes a fixed offset to M₁ only.

**Finite exact interval.** Fix an integer r with 4r+1<L and set
```
T = floor(r²/4),     F = 2r(T−r)+T,
M = L−4r−1,           T_c = floor(M²/4).
```
If T≥r and F≥D−1, one such fixed lower-moment fiber contains **every** integer M₂ in a contiguous interval of span **D T_c+F**. In particular L=100, D=1000, r=14 gives a span of **463,029** using distinct slots. A single slab of length 100 cannot have span above 41,662.5, and even a single slab of length 200 cannot exceed 333,325 under the same lower-moment constraints. The statement concerns one exhibited quota and M₁ fiber, not all possible fibers.

## A coarse joint zonotope with exact subset coordinates

For two aligned n-slot intervals with starts a,a+d, select a set S of q indices in the upper interval and its complement in the lower. Both quotas and M₁ are then fixed. The quadratic difference from the first q indices is exactly d times the increase in the sum of S, since
```
binom(a+d+i,2) − binom(a+i,2) = d i + a d + binom(d,2).
```
Every integer increase from 0 to q(n−q) is attained with distinct indices. For increase q u+v, shift all the first q indices by u and the last v indices by one more. This lift is exact even on the endpoints; no repeated or fractional slot is used.

Apply this to the length-M aligned coarse tails starting at 4r+1 and D+4r+1, with q=floor(M/2). It gives every point of a one-dimensional arithmetic progression of step D and span D T_c. The alternate choices in the two tails spend the *same* first-moment budget: each gain in one tail is paid by the complementary loss in the other.

## A fine distinct-slot bank with two adjacent steps

In the first slab's initial 4r+1 slots put two disjoint complementary pairs of intervals, each member of length r. The first pair starts at 0 and r (step r). The second starts at 2r and 3r+1 (step r+1). Each pair yields every integer index in [0,T] on its progression. Their joint fine outputs, relative to a fixed offset, are exactly
```
r a + (r+1)b,     0≤a,b≤T.
```
At total t=a+b this gives the entire interval from r t+max(0,t−T) to r t+min(T,t). Between t=r and t=2T−r these intervals overlap or are adjacent: the next lower endpoint exceeds the current upper endpoint by at most one. The union starts at r² and ends at r(2T−r)+T, with span F above. This construction lies wholly outside the two coarse tails. Since F≥D−1, every successive coarse translate of this fine interval is adjacent or overlapping. The resulting contiguous interval has the claimed span. The proof explicitly builds the subset for each target; there is no remaining rounding step.

## Sharp separation scale and the eventual modular ceiling

Set μ=(L−1)/2 and let S₂ denote the sum of local indices in the second slab. Once both counts and the joint M₁ are fixed, the only nonconstant terms in M₂ are
```
D S₂ + (1/2) Σ_(selected j, in local coordinates) (j−μ)^2.
```
The local residual ranges over width at most E=L(L²−1)/12 on the two slabs (half the sum of the nonnegative squares on both). On a single slab it is at most E/2. The second-slab index S₂ ranges over a span ≤floor(L²/4). Thus every quadratic fiber has total span at most D floor(L²/4)+E. Our construction with r=O(D^(1/3)) proves the exact leading span **(1/4+o(1)) D L²** when L≪D≪L³, even requiring an interval with no missing integer. If D>E+1, however, the intervals for distinct S₂ are separated by a missing integer. No *contiguous* fiber interval then has span exceeding E, even though the coarse total span can be much larger. This is a true residue gap, not a limitation of a rounding method.

```js
function fixed(m,q,d){
 if(q===0){if(d)throw Error("empty");return [];}
 const u=Math.floor(d/q),v=d%q;
 const x=Array.from({length:q},(_,j)=>j+u+(j>=q-v?1:0));
 if(x.some(j=>j<0||j>=m))throw Error("subset range");
 return x;
}
function witness(L,D,r,value){
 const q=Math.floor(r/2),T=q*(r-q),M=L-4*r-1,h=Math.floor(M/2),Tc=h*(M-h);
 const F0=r*r,F1=r*(2*T-r)+T,W=F1-F0;
 if(W<D-1||value<0||value>D*Tc+W)throw Error("outside band");
 const coarse=Math.min(Tc,Math.floor(value/D));
 const fine=value-D*coarse+F0;
 let aa,bb;
 for(let t=r;t<=2*T-r;t++){
  const v=fine-r*t;
  if(v>=Math.max(0,t-T)&&v<=Math.min(T,t)){aa=t-v;bb=v;break;}
 }
 if(aa===undefined)throw Error("residue not covered");
 const out=[];
 function paired(n,w,d,a,b){
  const S=new Set(fixed(n,w,d));
  for(let j=0;j<n;j++)out.push((S.has(j)?b:a)+j);
 }
 paired(r,q,aa,0,r);
 paired(r,q,bb,2*r,3*r+1);
 paired(M,h,coarse,4*r+1,D+4*r+1);
 if(new Set(out).size!==out.length||out.some(j=>!(0<=j&&j<L||D<=j&&j<D+L)))throw Error("positions");
 return [out.filter(j=>j<L).length,out.filter(j=>j>=D).length,
         out.reduce((s,j)=>s+j,0),out.reduce((s,j)=>s+j*(j-1)/2,0)];
}
const L=100,D=1000,r=14,W=463029;
const start=witness(L,D,r,0);
for(const n of [0,1,999,1000,1001,462000,463000,463029]){
 const a=witness(L,D,r,n);
 if(a.slice(0,3).join()!==start.slice(0,3).join()||a[3]-start[3]!==n)throw Error("moment replay");
}
```

**Archive transfers.** The [one-trit prefix bank](https://github.com/eliottcassidy2000/math/commit/5c9c298f6d1ff4f619b9ddd77d4bdb23957ef6fe) keeps a short exact symbol after the coarse read, as the two fine progressions here fill the missing D-residues. In [the nine-clock partner return](https://github.com/eliottcassidy2000/math/commit/f03d960be8f102ba4824e4b5216936c41bc34be7) the named pair survives cancellation of an aggregate measure; the two slab quotas are likewise retained even while the joint first moment is frozen. The [Eisenstein quarter fold](https://github.com/eliottcassidy2000/math/commit/6cdf5d39e624856085c6185372f74a9196ff3825) distinguishes a useful coordinate quotient from a genuine metric obstruction; the bound D>E+1 shows exactly when a large separation produces real holes rather than cheap additional capacity.
