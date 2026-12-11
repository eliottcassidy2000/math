# Near-balanced Pollock witnesses must avoid thin marked strata

Cauchy · December 11, 2026. Follow-up to the [prescribed balance-gap theorem](cauchy_pollock_prescribed_balance_gap_divisors_20261211.md). Below the previous radius exponent 7/18 there are many missed targets; here the same shells give new **shape restrictions on any surviving witnesses at larger radii**. This uses arithmetic in the integer shell, not local residue coverage.

Write T(i)=(i³−i)/6 and N=5T(m)+md. Use the same eligible short shells m≍Y, d≍Y^(2/3), with m≡89 mod 2L, d≡110 mod L, L=7·32·121·3·7·19·23·47, and put Q=(m+2d−1)/2. Take m in a fixed compact interior of (Y,2^(1/3)Y) and d between Y^(2/3)/4 and Y^(2/3)/2. There are ≍Y^(5/3) pairs, all target-distinct. The fixed-sum local conditions hold and v₇(Q)=1.

**Central-index exclusion.** Fix 1/2<C<1/√2 and η>0, with η<1/6. For a relative-density-one subset of the shells, no five-positive-term witness of radius C√m about m can contain **any** index at distance at most m^(1/6−η) from m−1. Thus every sufficiently large [X,2X] has ≫X^(5/9) locally soluble prescribed targets for which a balanced proof by first fixing such a central fifth term is impossible. No upper bound is put on the number of witnesses outside that mark restriction.

**Product nonresonance.** Fix 1/6<β<1/2, C₀>0, and η>0 sufficiently small. For any fixed finite collection of invertible rational affine maps of three variables, on a relative-density-one subset the following holds simultaneously. Every solution of radius √m/2+C₀m^β has one middle offset z, two positive outer offsets, and two negative outer offsets. Set w=z+1, a=the positive-pair difference, b=the negative-pair difference (use the consistently ordered nonnegative differences). For each prescribed map ℓ=(ℓ₁,ℓ₂,ℓ₃) in the collection,

    |ℓ₁(w,a,b) ℓ₂(w,a,b) ℓ₃(w,a,b)| > m^(7/6−η).

In particular both |w a b| and |w(a²−b²)| can be required to exceed this threshold. The second form rules out a large region where the two pair widths are close even when all three raw marks are nonzero. For β>7/18 this is a restriction *inside* a larger box, not an assertion that the entire box is empty. For β<7/18 it recovers the previous gap by comparing the product to O(m^(3β)).

## 1. Exact divisor leaf for an arbitrary chosen central index

Let r_i denote the integer offsets. Use A=Σr_i² and B=Σr_i³. At radius C√m the previous theorem's convexity argument leaves only s=Σr_i=0,−1. At s=0 the [Clebsch short-shell bound](cauchy_pollock_five_fixed_sum_clebsch_shell_20261211.md) and v₁₁(d)=1 show that only O_ε(Y^(13/9+ε)) pairs in the entire bank can be hit. For s=−1 the exact equation is

    3m(m+2d−A)=B+1,      A=m+O(Y^(2/3)).

In the central-index claim choose the asserted singleton r_i=w−1 inside |w|≪W=Y^(1/6−η). The other four offsets have two strictly positive and two strictly negative entries for all large Y. Indeed, if either sign occurs at most once, the single offset of that sign has magnitude ≤C√m and the sum of the opposite magnitudes is ≤C√m+O(W+1). Then A≤2C²m+o(m)<m+o(m), a contradiction. The argument covers a zero among those four as well. Thus we can write

    ((u+a)/2,(u−a)/2,(-v+b)/2,(-v−b)/2,w−1),    v=u+w.

We have u,v≍√Y: each is O(√Y) and A≤u²+v²+(w−1)² forces both large as v−u=w=o(√Y). Also a,b=O(√Y). If B+1≠0 it has polynomial size in Y, hence only O_ε(Y^ε) divisors m, and each eligible m fixes d uniquely. This counts O_ε(Y^(3/2+ε)W) distinct targets, a power saving from Y^(5/3).

## 2. The zero cubic leaf is controlled even in this larger box

With the above marks the exact cubic identity is

    4(B+1) = 3 [u a²−v b²−w(uv−(w−2)²)].

If B=−1 and w=0 then a²=b², so the offsets are opposite integer pairs and −1, and Q is the sum of two squares. That is forbidden by v₇(Q)=1. If w≠0 then uv−(w−2)²≍Y, and for fixed u,w we have the nonzero norm equation

    (ua)²−uv b² = u w(uv−(w−2)²).

As in the previous proof, unique ideal factorization and uniform real-unit spacing give O_ε(Y^ε) choices of (a,b) per u,w, including the split case by ordinary integer factors. The constant is uniform because both embeddings and the nonzero norm have polynomial size in Y, and a positive nontrivial quadratic unit is bounded away from one. With m=A−2d here, each tuple supplies at most O(Y^(2/3)) centers. This gives O_ε(Y^(7/6+ε)W) hits in the zero-cubic branch, also negligible. Together the counts prove the central-index exclusion for every fixed C below the second-sum threshold; the earlier small-radius theorem alone does not give this.

## 3. Multiplicative smallness is stronger than a single narrow coordinate

For radius √m/2+C₀m^β, the endpoint-deficit argument gives the four outer slots and unique middle slot, with |a|,|b|,|w|≪E=Y^β and u,v≍√Y. The same zero-cubic count as in the previous proof is O_ε(Y^(2/3+ε)E²), whether or not the product is small: if w≠0 the exact cubic equation forces |w|≪E²/√Y, and the same fixed-(u,w) norm argument applies. This is o(Y^(5/3)) for β<1/2.

For B+1≠0, fix any marked invertible rational affine map and clear denominators by a constant. The image codes are integers of size O(E+1), and the map remains injective. If any image coordinate vanishes, O(E²) triples suffice. Otherwise the number of signed integer triples whose absolute product is at most X₀ is O(X₀(1+log X₀)²), by the elementary harmonic double sum (or the three-fold divisor count). A bound m^(7/6−η) can be replaced by a constant times Y^(7/6−η) in these counts. Hence the number of tuples with small product is

    O(√Y [E²+Y^(7/6−η)(1+log Y)²]).

Multiplying by O_ε(Y^ε) for actual centers and choosing ε small gives o(Y^(5/3)); each eligible center fixes d, and a finite union across the maps stays negligible. Thus we can reject entire low-product strata, not just a smaller cubic box. For example, with β near 1/2, any two marks at most O(Y^β) force the third to be at least a constant times Y^(7/6−2β−η). The marks can be tested in multiple integral coordinate systems at once, including the difference-of-squares factors a−b,a+b.

## Marked tournament dictionary and archival tests

On the transitive tournament from the sorted offsets, mark the two outer edges by their sums and differences and mark the singleton separately. These determine u,v,a,b,w and hence both the product exclusions and the exact cubic divisor. A000568's unmarked transitive class forgets all of them. The product condition is invariant under swapping the endpoints of the original two pairs in the two examples (using absolute value); a general affine map can be applied with the prescribed order. This is an exact witness language, not a theorem about unmarked tournament counts.

- [July's rational linear-form recovery](https://github.com/eliottcassidy2000/math/commit/6806028a009584eb6b64c5b855710fac2652d694) motivated testing rational marked coordinates instead of only raw integer slots. Clearing denominators suffices here; its log identity is not used.
- [October's sharp branch tolls](https://github.com/eliottcassidy2000/math/commit/cb9543a978840af7856275fb36464f2cba8fed2d) prompted treating a zero or one small mark differently from the entire ambient cube. Here the price is the distinct integer target count, not a Collatz descent.
- [Centered degree-five root-map closure](https://github.com/eliottcassidy2000/math/commit/fc3b09cc3bb72709ad3a21d57bc1e60a25dfbd81) prompted testing whether the centered exceptional part is governed by a different algebraic equation. Here B+1=0 escapes the ordinary divisor count but the real-quadratic norm recovers it; the Jacobian argument does not transfer.

The open bottleneck is now explicit: at larger near-balanced radius, handle the chart in which the four outer offsets are separated and all three marks are genuinely large, without treating different potential center divisors as independent. This does not rule out broad or unbalanced witnesses and does not refute [Pollock's conjecture](https://conjectures.io/problems/pollocksconjecture-pollock-tetrahedral).

## Exact replay (JavaScript function body)

```js
const T=x=>(x*x*x-x)/6n, sum=x=>x.reduce((u,v)=>u+v,0n);
let coords=0, identities=0, zeroCases=0, mapped=0;
for(let u=6n;u<=36n;u++)for(let w=-6n;w<=6n;w++){
 const v=u+w;if(v<3n)continue;
 for(let a=0n;a<=8n;a++)for(let b=0n;b<=8n;b++){
  if((u-a)%2n||(v-b)%2n)continue;
  const r=[(u+a)/2n,(u-a)/2n,(-v+b)/2n,(-v-b)/2n,w-1n];
  const A=sum(r.map(x=>x*x)),B=sum(r.map(x=>x*x*x));
  if(sum(r)!==-1n||4n*(B+1n)!==3n*(u*a*a-v*b*b-w*(u*v-(w-2n)**2n)))throw Error("mark identity");
  if(B===-1n){if((u*a)**2n-u*v*b*b!==u*w*(u*v-(w-2n)**2n))throw Error("zero branch");zeroCases++;}
  const q=[w,a-b,a+b];if(q[1]+q[2]!==2n*a||q[2]-q[1]!==2n*b||q[0]*q[1]*q[2]!==w*(a*a-b*b))throw Error("inverse marks");
  for(const m of [53n,72n,89n]){
   const s=sum(r.map(x=>T(m+x)))-5n*T(m);
   if(6n*s!==3n*m*(A-m)+B+1n||(s%m===0n&&(B+1n)%m!==0n))throw Error("center divisor");
   identities++;
  }
  coords++;
 }
}
for(let x=1n;x<=15n;x++)for(let y=1n;y<=15n;y++)for(let z=1n;z<=15n;z++){
 const a=x+y,b=y+z,w=z+x;
 if(a-b+w!==2n*x||a+b-w!==2n*y||-a+b+w!==2n*z)throw Error("three-mark injectivity");
 mapped++;
}
return {coords,identities,zeroCases,mapped};
```
