# How long can an invisible Witt clock lift?

In the [cyclic clock theorem](https://github.com/eliottcassidy2000/math/blob/26d0c91c9c62c21d2c75d9cc84ba1fec8f14a09b/research/heraclitus_rh_witt_ghost_kernel_exact_cyclic_clocks.md), a fixed degree bound D gives exponent p^floor(log_p D) at every coefficient precision k, but those finite kernels do not form a surjective inverse system.

For fixed D let K_k be the ghost kernel over Z/p^k, and consider reduction K_(k+r)→K_k. At coefficient i, write v_i=v_p(i). The image is exactly the coefficient strings with i-th coefficient in p^max(0,k+r−v_i) Z/p^k (read this ideal as zero if the exponent reaches k). Necessity is the derivative formula, and sufficiency follows by lifting each coefficient independently to the ideal at precision k+r. The image size is
```
p^(sum_(i≤D) max(0,min(k,v_i−r))).
```
In particular the image is trivial as soon as r≥floor(log_p D), and this cutoff is sharp (if e=floor(log_p D)>0, take i=p^e and r=e−1). This also proves the inverse limit at fixed degree D is trivial, despite positive finite kernel size whenever D≥p.

The one-step lift quotient K_k / image(K_(k+1)) is elementary abelian of rank floor(D/p)−floor(D/p^(k+1)). The count follows by subtracting the two coefficient exponents. It is killed by p because an arbitrary integral lift of f∈K_k has t f'/f divisible by p^k, so raising the lift to the pth power multiplies that logarithmic derivative by p. More generally the quotient for a gap r is killed by p^r.

There is also a simple group law for the kernel of reduction: it is the product over i≤D of C_(p^min(r,v_i)). Taking the logarithm on 1+p^k t Z_p[t]/t^(D+1) identifies it with p^k times the coefficient module, preserving all p^j congruence subgroups for j≥k; the ghost restriction is that i times the i-th logarithmic coefficient be divisible by p^(k+r). This differs from the group law on the full ghost kernel because a congruence element already has every coefficient divisible by p^k.

Example D=8,p=2. The 64-element mod-4 kernel has its longest clock of order 8, but only 8 elements lift invisibly to mod 8, only 2 to mod 16, and none but the identity to mod 32. No rail placement can change this arithmetic transition law. It is a fixed-degree inverse-system result, not global geometric descent and not an RH estimate.

## Joint clock order and survival lifetime

Hardy's [independent precision-image result](https://github.com/eliottcassidy2000/math/blob/d1d33e09f17fadc0f933b26aeb62b05fb79a9a95/research/rh-witt-precision-images-and-divided-ghost-obstructions.md) supplies the natural subgroup interpretation for the same coefficient condition: the image is literally K_(k,floor(D/p^r)) under t↦t^(p^r). This is an injection preserving multiplication, so we can apply the exact cyclic clock theorem in the smaller degree, without presuming that clocks of different lifetimes are independent at the original cutoff.

Let S(E,u) be the number of elements of order dividing p^u in the proved decomposition at cutoff E (take the identity only for E=0). If that decomposition uses cyclic orders p^(a_j), then S(E,u)=p^(sum_j min(a_j,u)). For u≥1 the number of order p^u with lifetime exactly r is
```
S(floor(D/p^r),u)   − S(floor(D/p^r),u−1)
− S(floor(D/p^(r+1)),u) + S(floor(D/p^(r+1)),u−1).
```
For p=2,k=2,D=8 this yields exact counts:
| Additional digits survived | Order 2 | Order 4 | Order 8 |
| --- | --- | --- | --- |
| 0 | 12 | 12 | 32 |
| 1 | 2 | 4 | 0 |
| 2 | 1 | 0 | 0 |
The identity alone survives arbitrarily many digits. In particular some *small* order-two clocks already fail after one extra digit, so clock order does not determine survival, even for a single prime.
