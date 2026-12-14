# Remove the slope threshold in odd-prime signed affine rigidity

Let p be odd, a≥1, and c a p-adic unit. On Z_p keep the two named branches H(x)=x/2 and F_c(x)=(p^a x+c)/2. Put o=ord_p(2), w=v_p(2^o−1). [Euler's shared-image argument](https://github.com/eliottcassidy2000/abstract-structures/blob/dd4d0c78b63e7281a56c2301aa364a40006dd462/cards/marked-ray-escape/pascal-seam-two-stage-transition-rigidity.md) works directly for a≥w. It extends to **every a≥1**, even for a continuous map not assumed to be a congruence-preserving bijection. Uniform commutation modulo p^K (K≥A) forces identity modulo p^(K−A), where A=a·ceil(w/a). This is an upper bound on precision loss, not an optimality claim for a<w.

Take n=ceil(w/a) and G=F_c^n, whose slope λ=(p^a/2)^n has valuation A, and whose intercept b=(c/2)(1+p^a/2+…+(p^a/2)^(n−1)) is a unit. Set j=o·p^(A−w). The elementary odd-prime lifting identity gives v_p(2^j−1)=A (binomial expansion raises valuation by one for each p-power). Consequently G and H^j G H^-j have the same image b+p^A Z_p and intercepts differing by δ=b(1−2^-j) of exact valuation A. Both words still commute with the unknown map C modulo p^K; only the known affine maps are used to substitute modulo p^K. Comparing outputs gives C(z+δ)=C(z)+δ on the shared image modulo p^K. C(0)=0 modulo p^K by the H equation, so C(b)=b there by G. Integer multiples of δ are dense in p^A Z_p. Hence C fixes the shared image modulo p^K, and λ(C(x)−x)=0 modulo p^K for all x.

For a sign interchange F_c ↔ F_(-c), apply the preceding result to −J. More generally F_c and F_d for unit c,d have exactly one continuous branch intertwiner, x ↦ (d/c)x, by composing with inverse scaling. At the exceptional p=1093, a=1, c=1 the direct one-branch translate operates only at valuation ≥2; the two-step branch supplies slope valuation 2, so two digits suffice in the approximate theorem. The argument is entirely on the labeled modular/profinite branch diagrams, not the parity-guarded integer recurrence.

## Exact fixture
```python
p=1093
assert pow(2,p-1,p*p)==1
assert pow(2,p-1,p**3)!=1
# Euler's t can be replaced by p-1 in this fixture, since its 2-order
# divides p-1 and the multiplier is prime to p.
```
