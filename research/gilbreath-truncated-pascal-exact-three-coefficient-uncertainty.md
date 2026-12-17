# Exact truncated Pascal uncertainty at three coefficients

For width n≥2, let I={0,…,n−1} in binary subset order, and let F be a multilinear polynomial over any field with constant coefficient 1 and at most **three** nonzero coefficients. Put h=2^floor(log₂ n) and t=n−h. Then the least possible number of nonzero values on I is
```
max(h/2, t).
```
In particular every width from h through 3h/2 has the same minimum h/2. At width 3h/2 this is a third of the collar, not the half-width predicted by merely rounding the full-cube result. This solves the first non-power-of-two coefficient budget on every width. At budget 2^j the minimum is exactly ceil(n/2^j), attained by the product of 1−x_i on the j lowest bits. The latter follows immediately from the [marked-apex product inequality](https://github.com/eliottcassidy2000/math/blob/1fbebd65e0f0ff03f0d3578fdd9b70bd07b9af64/research/littlewood-gilbreath-pascal-contact-apex-sparsity-uncertainty.md).

## Proof for three terms

For two nonconstant monomials, denote their up-sets by U,V. If both coefficients are −1, the zero set is exactly U△V, over any field. If one or neither is −1, all zeros are inside one of the two monomial up-sets (in the latter case inside their intersection). Each up-set has at most floor(n/2) sites: it sits inside the positions with a certain binary digit set, and every such digit is set at most half the time on a prefix. One monomial alone also has this bound. It is therefore enough to maximize the symmetric difference, for which the claim is min(h,h/2+t).

Split at the highest bit e with value h. On the full lower cube two nonconstant monomials have symmetric difference at most h/2. To see this, nested up-sets are immediate. For incomparable monomials with degree at least 2 each has size at most h/4. If one is a singleton that is not in the other monomial, exactly half the second up-set lies in the first, so the symmetric difference is h/2. The same argument bounds the difference on an entire upper cube of width h whenever its two restrictions are nonconstant or zero. Bound their upper-prefix contribution further by t. This settles both monomials lower, and both upper except when an upper restriction is constant, in which case the lower contribution is zero and the upper is at most t. If exactly one is upper, the only remaining constant exception is the bare monomial x_e. Its upper symmetric difference is the complement of the lower monomial's up-set, giving total at most h even before truncating the upper half. Its lower contribution is still at most h/2. These are the two required bounds.

For t>0 take x_e and the singleton of value h/2, both with coefficient −1. They give h/2 zeros below and min(t,h/2) above. For t=0 and n≥4 use two different singleton bits; n=2 needs only one. This proves sharpness.

In the local binary two-gap code the common apex is one on both shores. A fixed three-coefficient budget therefore forces at least max(h/2,t)−1 nonzero entries on the other shore after the apex is omitted. At n=96 this gives 31, attained with two singleton coefficients beyond the pin. This is a truncated local binary-collar statement, not an odd-prime or actual-prime estimate. The mechanisms are the retained Pascal pin, the Ferrers-style separation into two interval sheets, and the [loss of integer height under the bit projection](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-omission-scan-binary-tail-and-parity-preserving-repair.md).

~~~js
for(let n=2;n<=128;n++){
 const h=2**Math.floor(Math.log2(n));
 const w=Array(n).fill(0);
 for(let m=0;m<n;m++)for(let x=0;x<n;x++)if((m&x)===m)w[m]++;
 let best=0;
 for(let i=1;i<n;i++){
  best=Math.max(best,w[i]);
  for(let j=i+1;j<n;j++)best=Math.max(best,w[i]+w[j]-2*(w[i|j]??0));
 }
 if(n-best!==Math.max(h/2,n-h))throw Error("width "+n);
}
~~~
