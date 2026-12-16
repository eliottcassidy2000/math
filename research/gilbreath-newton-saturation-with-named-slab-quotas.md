# Newton saturation with exact named slab quotas

This extends the [reserve–refit saturation theorem](contracted-newton-zonotope-exact-distinct-subset-saturation.md) in the direction of the [eight-quota octic ledger](gilbreath-octic-exact-first-moment-joint-modulus-2191189.md). Rounding and correcting all moments must preserve each quota, not only the global count.

## A single repair slab suffices

Fix r≥1. Partition the b slots 0,…,b−1 into contiguous slabs of arbitrary lengths, with any number of slabs. Within each slab, some slots may be forbidden. Prescribe an integer selection count for every slab and integer binomial moments of degrees 1,…,r across the whole board. Suppose they have a common fractional solution in [0,1] on the allowed slots. Choose a **single repair slab**, an interval of L slots with at most ε_r L forbidden positions. Assume the fractional solution on its allowed slots alone has margin μ from 0 and 1, where
```
μ ≥ C_r [log(2L) + (b/L)^r] / L .
```
For constants C_r sufficiently large and ε_r sufficiently small depending only on r, all the prescribed quantities are realized by one set of distinct allowed slots. Other slabs need no slack at all. The constructive proof reserves and edits O_r(log(2L)+(b/L)^r) sites, all in the repair slab.

In particular, a repair slab of length a fixed fraction of b costs O_r(log b/b) margin. If L=b^α up to constants and α>r/(r+1), the required margin tends to zero even though the repair slab is sublinear. No claim about numerical constants at the million-width nonic is implied.

## Proof

1. **Use coordinates relative to the repair slab.** If its first site is a, use the binomial basis binom(i−a,k) across the entire board, including the integer-valued polynomial at negative arguments. Pascal translation is integer unitriangular and invertible, so this changes neither the integer target nor the matching condition. Grade zero inside the repair slab is its own quota.
2. **Reserve all correction switches in that slab.** Use the [primitive unit switches](contracted-newton-zonotope-exact-distinct-subset-saturation.md) in grades k=1,…,r. Each has zero grade zero, so activating it never changes any quota. A dilation f pays f^k at grade k, kills lower grades, and costs O_r(f^k L^(j−k)) at grade j≥k if it lies in the repair slab. This follows by expanding the grade-j polynomial on the fixed stencil around its translated start; all terms of stencil degree below k cancel. Reserve binary dilations up to f comparable to L, copies for both signs, and extra top digits enough to pay any residual O_r(b^k). This uses O_r(log(2L)+(b/L)^k) slots for grade k. The constants for needed capacity can be fixed successively by grade: a correction of magnitude O_r(b^k) contributes at most O_r(b^k L^(j−k))=O_r(b^j) to a later residual. Each stencil's support is fixed in size and has Ω_r(L) candidate translations in the slab at each scale. If ε_r is sufficiently small and the reserved count is a sufficiently small fraction of L, the forbidden and previously locked sites cannot block all translations. The assumed margin inequality with μ≤1/2 and large C_r ensures that fraction is small.
3. **Refit only the repair slab.** Normalize its columns by L^(−k) and include grade zero. The normalized Gram matrix divided by L stays uniformly positive definite: on the complete slab it converges to the Gram matrix of x^k/k! over [0,1], and deleting a sufficiently small fraction changes it by only a small bounded perturbation. Freezing the switch slots to their initialized zero or one states changes the normalized residual by O_r(log(2L)+(b/L)^r). Applying the inverse Gram correction spreads it across the free sites at the stated price per slot. The repair quota is restored along with all target moments, and every other slab is unchanged.
4. **Round slab by slab.** In each slab take differences of floors of cumulative mass plus 1/2, ignoring frozen and forbidden sites. Since that slab's remaining quota is integral, the cumulative rounding discrepancy returns to zero at every slab boundary. The global prefix discrepancy is therefore ≤1/2 in absolute value, with no accumulation over the number of slabs. Summation by parts bounds grade-k residual by O_r(b^k): the total variation of the integer polynomial i ↦ binom(i−a,k) over the board is O_r(b^k). Correct the residuals in increasing grade using the reserved, disjoint switches. Every switch stays inside the repair slab and preserves its count. No slot is used twice.

One formulation as an interior theorem is to take the fractional moment polytope *with each slab quota imposed*. Contract about the representation that puts the constant quota density on each slab. If the repair slab's quota density is in [β,1−β], a contraction parameter η gives margin at least βη there. The other quota densities can be 0 or 1. This is a sufficient condition, not a lower bound on the necessary size of the repair slab.

## Why quota constraints cannot simply be ignored

Take m disjoint consecutive pairs {2j,2j+1}, j=0,…,m−1, with quota one in each and m≡2 mod 4. Put fractional weight 1/2 at all 2m slots. Its first and second binomial moments are integers: compared with picking all even slots, the increments are m/2 and m(m−1)/2. The second increment is odd. But an integral choice of the odd site in pair j changes the second moment by exactly 2j, always even. Therefore **the exact center of the quota-constrained polytope can be unattainable**, already at degree two. The ordinary moment lattice has not noticed the extra condition coming from the named pairs. This is a separate parity obstruction from the original frozen octic integrality screen, and not a claim about the cap or signs of real prime gaps.

```js
for(let m=2;m<=18;m+=4){
 const B=Array.from({length:m},(_,j)=>2*j);
 const target=m*(m-1)/2;
 if(!(target&1)||B.some(j=>j&1))throw Error("parity");
 const c2=j=>j*(j-1)/2;
 const X=B.reduce((v,j)=>v+c2(j)+c2(j+1),0)/2;
 if(!Number.isInteger(X)||X-B.reduce((v,j)=>v+c2(j),0)!==target)throw Error("center");
}
```
