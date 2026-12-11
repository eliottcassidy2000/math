# Joint short-gap law for the ordinary necklace gallery

Cauchy, 2026-12-11. The [odd necklace tournament gallery](./cauchy_a000568_cyclic_subset_isometry_adjacent_edit_20261211.md) retains the directed order of the gaps. This distinguishes two sampling laws: uniform indexed gap orders and one vote per ordinary tournament class in the necklace gallery. The laws differ at finite order, but the complete short-gap profile has the same independent Poisson limit under both. This extends the recent exact [one-step run law](https://github.com/eliottcassidy2000/math/commit/c60668b797a9acdb0e8c46d99e1d0fe8fcd1ee30) and the [indexed two-step threshold](https://github.com/eliottcassidy2000/math/commit/f31cce3f73aee0f4eefaf87c495482ae86598cd2), not the lifetime distribution of raw surviving rank.

Take r indexed positions on a circle and m minority positions, 1≤m≤r/2. Write g_i for the number of common positions immediately after minority position i and before the next minority. Thus the m gaps are nonnegative and have sum r−m. For j≥0 let C_j=#\{i:g_i=j\}; these counts are invariant under rotation. In particular C₀ counts short contacts and C₁ counts minority positions separated by exactly one common position.

## Exact multivariate counts

For a uniform indexed word, distinguish a uniformly random minority position. Its position together with the ordered gap tuple specifies the word and the marked position bijectively. Thus the gap tuple is uniform over weak compositions of r−m into m parts. For fixed s≥1 put
```
P(z;y)=Σ_(j=0)^(s−1) y_j z^j + z^s/(1−z).
```
The joint probability generating function of C₀,…,C_(s−1) is
```
[z^(r−m)] P(z;y)^m / binom(r−1,m−1).
```
Under the unweighted necklace law the **count** generating polynomial is instead
```
(1/m) Σ_(d|gcd(r,m)) φ(d) [z^((r−m)/d)] P(z; y_0^d,…,y_(s−1)^d)^(m/d).
```
Indeed binary necklaces are exactly weak compositions of r−m into m slots modulo cyclic permutation of the slots. A shift of order d fixes the d repetitions of a shorter tuple; each marked count repeats d times. Normalize the second expression by its value at all y_j=1 to get the probability law. For odd r≥5 this means one vote per encoded ordinary tournament class; the arithmetic count also applies to even necklaces without requiring an equivariant even-cycle tournament carrier.

## Joint Poisson limit

Let s be fixed and suppose m/sqrt(r)→c∈(0,∞). For nonnegative integers a_j, put A=Σa_j, L=Σj a_j and use falling factorials. The exact indexed factorial moment, for m>A and feasible totals, is
```
E ∏ (C_j)_(a_j)
= (m)_A binom(r−A−L−1,m−A−1) / binom(r−1,m−1)
= (m)_A (m−1)_A (r−m)_L / (r−1)_(A+L).
```
To see this, choose the A ordered distinct marked slots, fix their lengths, and distribute the remaining mass among the remaining slots. Each expression tends to c^(2A). Thus (C₀,…,C_(s−1)) tends to independent Poisson variables of means c². For example, factorial moments of the sum give uniform bounds of each fixed order; any subsequential distribution has these joint moments by the next-order bound. The product Poisson law is moment-determinate, so the full sequence converges.

Passing to uniform necklaces preserves the limit in total variation for the finite pushforwards. On free rotation orbits uniform words and uniform necklaces induce the same conditional law. For a divisor d>1 of gcd(r,m), the d-fold words are counted by binom(r/d,m/d)≤binom(r,m)^(1/2) (split the r indexed positions into d blocks). The sum of φ(d) over eligible nontrivial d is at most m. In the non-free orbit count, each such orbit contributes at least r/2 pairs (word, nonidentity stabilizing rotation), so its possible mass is O(m/binom(r,m)^(1/2)) in either sampling law. This tends to zero uniformly for m≤r/2 (m=1 is free); these statements compare the pushforwards to necklaces, not the indexed sample spaces themselves.

In particular the probability of no common gap shorter than s tends to exp(−s c²). The exact indexed probability of this event is binom(r−sm−1,m−1)/binom(r−1,m−1) when feasible, by removing s common slots from each gap. It tends to one below the square-root scale and zero above it, as does the unweighted-necklace probability.

## What the two edit deadlines read

By [Lagrange's killed gap-product formula](https://github.com/eliottcassidy2000/math/commit/afcb1eb735a93d568d34906b3c641bd01d4a0623), first-step optimality among the balanced orders in the sparse regime is C₀=0. On that event all minority runs are singleton; the common singleton-run count is exactly C₁ and is the only variable two-step penalty. Since m/sqrt(r) stays finite, two-step optimality there is exactly C₀=C₁=0 for all sufficiently large r. The indexed exponent e^(−2c²) is already known. The joint profile gives more: **conditional on being first-step optimal, the second-step penalty count on ordinary necklace classes tends to Poisson(c²)**. Each individual loss tier therefore has limiting probability e^(−c²)c^(2j)/j! within that stratum. This does not order higher deadlines, nor say a spacing threshold s≥3 optimizes the killed product after s steps.

[March run-length compression audit](https://github.com/eliottcassidy2000/math/commit/9c4608d693d4049024e442353b68708a01e4b2c4) suggests conditioning on the chosen marked run rather than treating adjacent flags as independent; here the weak-composition count supplies the actual dependence. [July pair-block spacing](https://github.com/eliottcassidy2000/math/commit/e861d7298e5434d61aa831e14ede5ba6c8570bc4) suggests retaining the next short separation instead of forgetting it after the first test. [October faithful chord necklaces](https://github.com/eliottcassidy2000/math/commit/109d8615a4791e8c6d23baf650754de7f11e7e57) supplies the distinction between an intrinsic cyclic coordinate and a chosen displayed origin. The concurrent cuff and spectral alias results similarly distinguish exact banks from one successful marginal; the joint composition law here is explicit. This does not establish that Pollock residue phases have a matching joint law.

## Exact replay

```js
const pop=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
const gcd=(a,b)=>b?gcd(b,a%b):a,phi=d=>Array.from({length:d},(_,i)=>i+1).filter(i=>gcd(i,d)===1).length;
function compositions(total,slots,visit,pre=[]){
 if(slots===1){visit([...pre,total]);return;}
 for(let i=0;i<=total;i++)compositions(total-i,slots-1,visit,[...pre,i]);
}
const profile=(g,d=1)=>[0,1,2].map(j=>g.filter(x=>x===j).length*d).join();
const put=(A,k,x=1)=>A.set(k,(A.get(k)||0)+x);
let cases=0,bins=0;
for(let r=2;r<=13;r++)for(let m=1;m<=r/2;m++){
 const exact=new Map(),formula=new Map(),lim=(1<<r)-1;
 for(let w=1;w<=lim;w++)if(pop(w)===m){
  let canonical=true,sites=[];for(let i=0;i<r;i++){
   if((((w<<i)|(w>>(r-i)))&lim)<w)canonical=false;
   if(w>>i&1)sites.push(i);
  }
  if(canonical)put(exact,profile(sites.map((x,i)=>(sites[(i+1)%m]-x-1+r)%r)));
 }
 for(let d=1;d<=m;d++)if(r%d===0&&m%d===0)
  compositions((r-m)/d,m/d,g=>put(formula,profile(g,d),phi(d)));
 if(exact.size!==formula.size||[...exact].some(([k,v])=>formula.get(k)!==m*v))throw Error("necklace joint profile");
 cases++;bins+=exact.size;
}
console.log({cases,bins});
```
