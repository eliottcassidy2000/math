# Fixed terminal bands cannot send a bounded-budget path to the prime-3 wall

2026-12-14. **For every fixed nonnegative integers r and H, eventually every backward path from the left wall of the actual prime half-gap triangle to any of its r+1 newest top gaps skips more than H odd siblings (hence has skipped-sibling sum greater than H).** In particular no origin of bounded height in a fixed-width terminal band can feed any positive wall cell at late times. This excludes all terminal routes in the band, not just the one that discards left endpoints at every step. It does not cover origins whose initial height grows, or moving bands of unbounded width.

[Hadamard's fixed-origin expiry](https://github.com/eliottcassidy2000/math/blob/8b9fa5aa4d1c6bc75cdd96eef3f1e0b5f99c75b7/research/gilbreath_prime_origins_all_finite_budgets_expire_20261214.md) controls a fixed origin on the other side of the tape. [Cauchy's terminal births](https://github.com/eliottcassidy2000/math/blob/a8e23bb85efb2a59263e012eea42e1bfb9084da1/research/gilbreath_sparse_hot_provenance_forest_20261214.md#actual-terminal-hot-arms-have-no-absolute-depth-bound) show terminal ancestry can survive arbitrarily long at some origins; the present result is a bound on the cost of the full trip of length n−1, not a uniform bound on the trip length an origin can survive.

## 1. A cheap path makes the antidiagonal transform piecewise periodic

Index n prime half-gaps by 0,...,n−1 and b_i=(p_i−1)/2 mod 2 for i=0,...,n, with p_0=3. Set c=P(b_n,...,b_0), where P is the involutive binary Pascal transform. Use Delta=1+S, where S advances an index on a tape. The elementary Pascal identity P(Su)=Delta(Pu) holds on valid indices: this is Pascal addition for two adjacent binomial rows.

A backward path from the wall starts from interval [0,n−1] of gap indices. At interval [l,v] choosing to discard the left endpoint takes [l+1,v], and skips sibling [l,v−1]. Its height modulo 2 is (Delta^(v−l)b)_l, equivalently the degree-(v−l) Pascal read from prime p_v going left. In terms of c it is (Delta^e c)_k with e=n−v and k=v−l. A right discard instead bumps e up by one. Every step decreases k by one, and a path ending at any gap index ≥n−1−r has at most r right discards.

Assume the path skips at most H odd siblings. The indices k=1,...,n−1 can therefore be partitioned into at most O(r+H+1) contiguous pieces, with singletons for right discards and for odd left skips; on each remaining piece Delta^e c=0 with fixed 1≤e≤r+1. Choose a fixed dyadic period P0≥r+1. Then Delta^P0=1+S^P0 and Delta^P0 c=Delta^(P0−e)Delta^e c. For each pair of indices in one piece separated by P0, the entire needed range lies in that piece. Thus c itself is P0-periodic **within each piece**. Add c_0 and c_n as singleton pieces. The period and number of pieces are bounded uniformly in n, with no restriction on their moving cutoffs.

## 2. Inverting a piecewise periodic Pascal edge

The new input to [Fermat's moving Lucas lemma](https://github.com/eliottcassidy2000/math/blob/34883f3ccd04a9ab1f7975617e852689b7b9403a/research/fermat_gilbreath_actual_antidiagonal_odd_count_diverges_20261214.md) is that boundedly many periodic pieces, not merely boundedly many ones, suffice. Every piece is an XOR of truncated residue classes j≡a mod P0 on that interval, and an interval is the XOR of two prefixes. With j=P0 v+a and inverse read index k=P0 u+b, the read of one truncated residue class 0≤v≤h is, for u≥1,

    1[a is a bit-submask of b] * sum_(v=0)^h binom(u,v)
      = 1[a is a bit-submask of b] * binom(u−1,h) mod 2.

The factorization is Lucas; the summation identity is Pascal telescoping in F_2. A negative cutoff gives zero; a cutoff beyond the read range gives zero as well. Hence the inverse read is an XOR of boundedly many moving Lucas columns, multiplied by tests on the low bits. At a fixed forward index i, k=n−i. Pass to a subsequence fixing n mod P0, and then work separately on each residue of i mod P0. There, u−1=floor(n/P0)−floor(i/P0) minus a fixed integer, and b is fixed. The moving Lucas compactness lemma applies to each bounded collection of columns on every such residue: each limit is either eventually constant on a dyadic phase or supported on a density-zero set. Interleaving the finitely many residues gives one fixed-period word agreeing with the forward prime labels outside a density-zero set.

## 3. The prime obstruction

This contradicts the [prime-ending repair argument](https://github.com/eliottcassidy2000/math/blob/34883f3ccd04a9ab1f7975617e852689b7b9403a/research/fermat_gilbreath_actual_antidiagonal_odd_count_diverges_20261214.md#prime-obstruction-and-the-gap-to-cooling): [Maynard's consecutive-prime cluster theorem](https://arxiv.org/abs/1405.2593), applied separately to the two reduced classes mod 4, gives a positive proportion of monochromatic runs of each color for any fixed length. At length equal to the candidate period, at least one color forces a positive proportion of mismatches, after dividing by the bounded overlap between windows. Hence no sequence of cheap fixed-band wall paths can have endpoints tending to infinity.

This is independent of a near-cap threshold: the theorem bounds the cost of every candidate path; on the greedy path the predicted cost equals the actual origin height less the apex. It gives no rate for the moving r or H needed for unrestricted Gilbreath.

Archive lenses used in this pass: [affine Kummer packets](https://github.com/eliottcassidy2000/math/commit/fca54a6d1ad3ea03dc0c43644703c95fe1cc6ad4) prompted splitting the moving addresses into a common collection of translates; [Fibonacci/Frobenius clocks](https://github.com/eliottcassidy2000/math/commit/d2b3e3c8) suggested separating the low phase from the large coefficient address; [the Pollock moment wash](https://github.com/eliottcassidy2000/math/commit/7c444ff5930e3c9bcd0b24305044dce03762efa7) suggested subtracting boundary cutoffs rather than enumerating the interior of a long piece.

## Finite identity replay

Checks 90,925 exact instances of the truncated inverse and sibling read on binary tapes. This is not a numerical deadline for the primes.

```js
const inc=(i,j)=>(i&j)===j;
const pascal=(a,j)=>a.slice(0,j+1).reduce((v,x,i)=>v^(inc(j,i)?x:0),0);
let count=0;
for(const P of [1,2,4,8,16])for(let a=0;a<P;a++)
 for(let h=-1;h<=20;h++)for(let k=P;k<128;k++){
  const c=Array.from({length:k+1},(_,j)=>+(j%P===a&&Math.floor(j/P)<=h));
  const right=+(h>=0&&inc(k%P,a)&&inc(Math.floor(k/P)-1,h));
  if(pascal(c,k)!==right)throw Error("truncated inversion");
  count++;
 }
for(let n=2;n<=32;n++)for(let trial=0;trial<32;trial++){
 const b=Array.from({length:n+1},(_,i)=>+(((i+4*trial+3)**3%113)<57));
 const c=b.slice().reverse().map((_,j)=>pascal(b.slice().reverse(),j));
 let l=0,v=n-1;
 while(l<v){
  if(((l+4*v+trial)**3%127)<75){
   const k=v-l,e=n-v;
   let rhs=0;for(let s=0;s<=e;s++)if(inc(e,s))rhs^=c[k+s];
   if(rhs!==pascal(b.slice(l,v+1),k))throw Error("left shelf formula");
   count++;l++;
  } else v--;
 }
}
console.log(count);
```
