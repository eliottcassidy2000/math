# The wild Frobenius quotient pays a spaced triangular index

This extends Euler's sharp first wild step to every depth for an equidistant split cluster, including every totally ramified cyclic extension of prime degree. It concerns an actual **quotient of the whole lattice**, not a subquotient.

## Statement

Let A be a DVR with fraction field K, uniformizer π, and residue field of size q. In the split normalization N=A^e let R be diagonal with distinct entries ρ_1,…,ρ_e, each of valuation one. Fix a marked target λ∈π²A, such as λ=π^p for residue characteristic p. Write
```
δ = min_{i≠j} v(ρ_i−ρ_j) ≥ 1.
```
For an R-stable full lattice L⊂N, give A/π^n the R-action by λ. If L surjects on this marked module, then
```
length_A(N/L) ≥ δ * binom(n,2).
```
If n branches have pairwise distances of valuation exactly δ, the bound is attained by a lattice containing the full polynomial evaluation lattice T=A[R]·(1,…,1). Thus equality gives index q^(δ binom(n,2)); it is valid for all n≤e in an equidistant cluster. There is no such quotient for n>e, by the determinant of R−λ.

More precisely, put the ordinary Smith exponents of L inside N in sorted order a_i. Greedily partition these exponents into groups: start with the least unassigned value u, group all remaining values in [u,u+δ−1], and repeat. If there are s groups, the largest possible depth of a marked quotient is at most s. If index is minimal at depth n, the positive exponents of L must be exactly δ,2δ,…,(n−1)δ, each once.

## Proof of the spacing bound

In an A-basis of N adapted to the Smith exponents, write L=D_a A^e, with D_a having diagonal π^(a_i). Put U=(R−λ)/π. The determinant of U is a unit. On N, U is a scalar modulo π^(δ−1), so its off-diagonal entries in *any* integral basis of N have valuation at least δ−1. Stability of L also gives v(U_ij)≥a_i−a_j−1.

Let b_i∈{0,…,s−1} be the number of the group containing a_i, starting at zero. Let c_i=a_i−b_i. Then D_c⁻¹ U D_c is integral. Diagonal entries were already integral. For off-diagonal entries write t=a_i−a_j; their valuation after this conjugation is at least
```
max(δ−1,t−1) − t + b_i−b_j.
```
If t≥δ, the rows belong to different groups and b_i−b_j≥1. If 0≤t<δ, monotonicity suffices. If t<0, then b_j−b_i≤−t, since group numbers can increase by at most one in a step between successive distinct integer exponents. These three cases give nonnegative valuation. The conjugated matrix has unit determinant, so its inverse is integral too.

In the L-basis, R−λ has matrix πD_b⁻¹(D_c⁻¹ U D_c)D_b. Its inverse therefore has denominators of exponent at most s. By Smith form this bounds the largest invariant exponent of the cokernel. A marked cyclic quotient of depth n requires that exponent to be at least n. Thus s≥n. The starting exponents of the first n groups are at least 0,δ,…,(n−1)δ, so the index bound follows. At equality, these starts are exact, and all remaining a_i must be zero.

## Equality from a Vandermonde block

Choose n branches S with pairwise separation valuation δ. Use their polynomial evaluation lattice on S, and all of A on the other branches. This contains T. The Vandermonde determinant gives length δ binom(n,2); one may also use the Newton basis, whose i-th column is divisible by π^(δi), with a unit triangular matrix after these factors are extracted. On S the lattice is A[X]/(∏_{i∈S}(X−ρ_i)). Evaluation at λ modulo π^n is well defined and onto: each λ−ρ_i has valuation exactly one. Ignoring the other branches gives the required quotient of the whole lattice.

## Wild cyclic prime-degree example

For a totally ramified cyclic extension of degree p, the [lower ramification groups](https://www.math.columbia.edu/~chaoli/docs/ClassFieldTheory.html) have just the order-p group and the identity. If the break is t, every nontrivial automorphism has v(σπ−π)=t+1. Applying an automorphism to a pair of conjugates shows that all branch separations have δ=t+1. Therefore every quotient depth 1≤n≤p has sharp exponent (t+1) binom(n,2). For the real cyclotomic cubic over ℚ₃, take π=1+(ζ_9+ζ_9⁻¹). Its Eisenstein polynomial is X³−3X²+3, so v(f′(π))=4. There are two pairwise differences in f′(π), both of valuation δ, so δ=2. The three indices are 1, 9, 729. This is the wild counterpart of the ordinary triangular tame cost, not an absolute-shtuka construction.

When separations are not equidistant, the spacing bound still holds, but equality may fail once n exceeds the size of the largest minimally separated cluster. Optimizing with the entire ramification tree remains a separate question.

## Exact replay of the exponent compression

```js
const insist=(x)=>{if(!x)throw Error("failed");};
let checks=0;
for(let d=1;d<=5;d++)for(let e=1;e<=6;e++){
  function go(a,low){
    if(a.length<e){for(let x=low;x<=11;x++)go([...a,x],x);return;}
    let starts=[], b=[];
    for(const x of a){if(!starts.length||x-starts.at(-1)>=d)starts.push(x);b.push(starts.length-1);}
    for(let i=0;i<e;i++)for(let j=0;j<e;j++)if(i!==j){
      const t=a[i]-a[j];
      insist(Math.max(d-1,t-1)-t+b[i]-b[j]>=0);
    }
    const s=starts.length;
    insist(a.reduce((p,v)=>p+v,0)>=d*s*(s-1)/2);
    checks++;
  }
  go([],0);
}
console.log(checks+" exponent vectors checked");
```


## Two whole quotients at depth three: a sharp joint index

The single-quotient estimate was also obtained independently by [Hardy](https://github.com/eliottcassidy2000/math/commit/7fbdad2cab77bc7bc71ae0c5763d1e3452288b9d). The compressed flags give a distinct joint consequence. Suppose δ≥2. Asking for a surjection to two copies of A/π³ with the **same** marked right action λ costs length at least 6δ. If there are six mutually minimally separated branches, this is sharp. This is a surjection onto the direct sum, not two maps that may reuse one direction.

To prove it, if the compressed flag has s≥4 groups, the four starts already cost δ(0+1+2+3)=6δ. With s<3 even a single quotient is impossible. More generally, if the compressed flag has exactly s=n groups, the number of cyclic Smith factors of R−λ of exponent at least n is at most the size of **every** group, as follows.

Write V=D_c⁻¹ U D_c. Its reduction modulo π is block lower bidiagonal in the group decomposition. For a block above the diagonal use a_i<a_j and b_j−b_i≤a_j−a_i; the entry bound is then at least δ−1>0. For a block at least two steps below the diagonal, the bound is at least b_i−b_j−1≥1. Since V has unit determinant, its diagonal blocks are all invertible modulo π. In the reduction of
```
π^n (R−λ)_L⁻¹ = π^(n−1) D_b⁻¹ V⁻¹ D_b
```
the only potentially nonzero block is from the first group to the last. The displayed integral matrix has mod-π rank equal to the number of Smith exponents of (R−λ)_L equal to n, because none is larger. The surviving block is the last-first block of V⁻¹ mod π. The inverse of a block lower bidiagonal matrix gives it as a product of the consecutive lower blocks and inverse diagonal blocks. Its rank is bounded by every intervening block size. At n=3 a joint two-copy quotient therefore requires two entries in each group, costing at least 2δ+4δ=6δ. For equality, put the three-point evaluation lattices on two disjoint triples and leave all other branches normalized. The Vandermonde construction gives both full quotients and total length 6δ. In particular this applies to equidistant wild cyclic fields of prime degree p≥7.

For general n and s>n the number of long directions is not determined by the first-to-last product alone. The multiplicity and full-tree refinements are separate problems.
