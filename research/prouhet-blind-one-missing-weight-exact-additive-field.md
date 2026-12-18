# One missing weight: exact blind counts in additive prime-field spaces

Fix m groups and require that every survivor set of size at least s yield a uniform weighted sum in the additive space F_p^H. Write r=m−s+1. Suppose each survivor's scalar weight ranges independently over all nonzero elements of F_p **except one**, with p odd, and at most s−1 groups are immobile. Then the exact number of equally weighted boards is

    p^max(H, r−floor(r/(p−1))).

Every admissible list size is divisible by that number. For example, four effective groups with weights 1,2,3 over F₅ need only 125 boards, versus 625 if all four nonzero weights are allowed. This is an elementary-abelian output; it does not replace it with Z/p^H.

## Lower bound

Rescale to make the missing weight −1; multiplication by a unit preserves uniformity. For any surjective linear functional F_p^H→F_p the induced list is a feasible wheel over F_p with allowed weights 1,…,p−2. The [intermediate-coefficient interpolation theorem](https://github.com/eliottcassidy2000/math/blob/8cd7f66a37100ab3776e705ecf6a2c95dcaed45f/research/prouhet-blind-cyclic-wheel-unknown-unit-weights.md) forces its length to be divisible by p^ceil((p−2)r/(p−1)). Uniformity on F_p^H also forces divisibility by p^H. The first exponent is d=r−floor(r/(p−1)), proving the claimed lower bound.

## Upper bound: forbid the missing weight in the kernel

Pin s−1 groups (including immobile ones) and consider the r active groups. Divide them into complete blocks of p−1 and a remainder. Let W:F_p^r→F_p^d act independently on the blocks. On each complete block its kernel is the span of v=(1,2,…,p−1), so its rank there is p−2. On the remainder use the identity. Concretely take outputs x_i−(i+1)x_0 for indices i=1,…,p−2 within a complete block.

Any allowed active coefficient vector c has entries zero or allowed weights, and is nonzero because there are only s−1 pinned groups. It cannot lie in ker W. A nonzero component of a kernel vector in a complete block uses every nonzero value in F_p, including the missing weight; the remainder kernel vanishes. Hence Wc≠0 for all survivor and weight choices.

Put K=max(H,d), embed F_p^d linearly into F_(p^K), and let a_j be the field-valued column for active group j. Use one board for each U in F_(p^K), assigning group j the value π(a_j U) in F_p^H for any fixed surjective linear projection π. A survivor sum has the form π(aU)+constant with a≠0. Multiplication by a permutes the field; the projection is uniform. This hits the lower bound and allows arbitrary fixed values on the pinned groups.

## Cyclic wheels: what carries change

For Z/p^h the same argument gives an exact count **when h=1**. For general h, when weights can be arbitrary lifts of the allowed residue classes, the linked interpolation bound is p^(h+d−1). One upper bound is p^(hd): enumerate all U in (Z/p^h)^d and lift the entries of W to integers. For each allowed c, at least one entry of Wc is a unit, so a dot product against the independent uniform U coordinates is uniform. Sliding arbitrary compound windows cannot simply replace this by p^(h+d−1): coefficients earlier than the first unit may be nonzero multiples of p and can interfere with the digit-by-digit pivot. The cyclic equality at h>1 is not claimed here.

For squarefree moduli, impose a missing nonzero weight independently in each odd prime factor (and, if 2 divides the modulus, use its sole nonzero weight there). Prime-field projection and CRT give the product of the sharp per-prime board counts; unlike cyclic higher powers, there is no carry obstruction between different prime factors.

## Exact kernel check

```js
function audit(p,r){
 const d=r-Math.floor(r/(p-1));
 let count=0;
 function span(a){if(a.length<r){for(let x=0;x<=p-2;x++)span(a.concat(x));return}
  if(a.every(x=>!x))return;
  let out=[],i=0;
  for(;i+p-1<=r;i+=p-1)for(let j=1;j<p-1;j++)out.push((a[i+j]-(j+1)*a[i])%p);
  while(i<r)out.push(a[i++]);
  if(out.length!==d||out.every(x=>!x))throw Error([p,r,a]);
  count++;
 }
 span([]);return [d,count];
}
if(String([[3,5],[5,4],[5,7],[7,6]].map(x=>audit(...x)))!=="3,31,3,255,6,16383,5,46655")throw Error("audit");
```

This is an exact construction for a synthetic weighted sampler. It is not a statement about prime-conditioned digit distributions.
