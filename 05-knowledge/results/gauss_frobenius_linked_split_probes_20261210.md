# Linked split-only Artin probes recover the missing cross-ratio

The [degree-density counterexample](https://github.com/eliottcassidy2000/math/commit/5b533cfb256789f235f9756db42a65fb080c458a) loses projective information, and [coherent exponent probes](https://github.com/eliottcassidy2000/math/commit/7f3cb1990288cd933fd2c4c1ccfad08cc6db9d37) recover it. Coherent generator choices in the individual cyclic fields are *not necessary*. One can instead keep a bounded bank of calibrated rational primes and ask binary questions on linked products: is the Artin symbol of that ideal trivial in the given cyclic factor? A product's trivial symbol does not require its prime factors to split individually.

## Four lines in dimension two

Normalize the four projective forms to ℓ1=x, ℓ2=y, ℓ3=x+y, ℓ4=x+λy. Take source primes whose Frobenius vectors X,Y obey
```
ℓ1(X)=0,       ℓ2(Y)=0,
ℓ2(X)≠0,      ℓ1(Y)≠0,
ℓ3(X+Y)=0.
```
These are already split-only tests, with the last one on the product of the two primes. Necessarily X=(0,a), Y=(−a,0), a≠0. Thus the fourth field's Artin symbol for the product with exponent t on the second prime is trivial exactly when t=λ. The linked joint density for the above calibration and this last equality, over two independent rational prime sources, is (p−1)/p^4 when t=λ and zero otherwise. This recovers the cross-ratio without choosing a generator of any of the four cyclic groups. It is not a claim that the one-prime splitting law is sufficient. In the calibrated two-source model, testing the fourth factor on any group word is an equality query for at most one of the p−2 allowable λ values; the worst-case number p−3 of adaptive binary queries is optimal under this restriction.

In the degree-11 example with sites 23,67, the prime 3 has (x,y)=(0,6), and 127 has (x,y)=(10,0). Use the bank (3,127), with 127 raised to the sixth power as the second calibrated symbol. The Artin split test in the fourth field at the formal product 3·127^(6t) is true exactly for t=λ (mod 11), once the third field has confirmed calibration at t=1. No arithmetic field parameter was changed.

## General reconstruction from split-only products

Suppose the marked forms span a rank-r space and their matroid is known from the joint densities. Fix a basis of r marked forms as anchors. The support of each form in this anchor basis is known: its j-th coefficient is nonzero iff replacing anchor j by that form preserves rank. For each anchor axis j select one unramified rational prime split at all other anchor fields and nonsplit at j; Chebotarev gives positive density for each. Let X_j be its nonzero axis vector. The prime itself is a bank label: all subsequent probes only take products of powers of these r primes.

Make a graph on the axes, joining j,k when some marked form is nonzero on both. Take a spanning forest and choose one witnessing form for each forest edge. By raising each new axis prime to a calibrated power t∈F_p^×, impose triviality of the witness on the sum of that axis and the already calibrated parent axis. There is exactly one valid t, and it is found using split-only queries. A forest guarantees compatibility because each new axis has only one earlier calibration. The chosen bank scales are fixed up to a common scalar on each connected component for a fixed list of witnesses.

Now for a marked form ℓ_i choose any known support axis j. For each other support axis k query the products giving X_k+tX_j. Exactly one t≠0 makes ℓ_i vanish, and −t is the ratio of its coefficients in these calibrated coordinates. Off-support entries are already zero. Thus the procedure recovers every projective row. Each row lies within one graph component, so the residual common scalar per component has no effect on the answer. If there are c components and row support sizes s_i, at most
```
(p−2) [ r−c + Σ_i(s_i−1) ]
```
binary Artin-symbol tests after selecting the source primes suffice: among the p−1 nonzero choices the last one is inferred. This gives a generator-free alternative to recording actual Frobenius exponents, at a controlled query cost.

## Small replay for the displayed bank

```python
def exp_at(q,p,g):
    d=(p-1)//11
    return next(j for j in range(11) if pow(g,d*j,p)==pow(q,d,p))
def vector(q):
    i,j=exp_at(q,23,5),exp_at(q,67,2)
    return ((i+j)%11,(i+2*j)%11)
assert vector(3)==(0,6) and vector(127)==(10,0)
for lam in (2,3):
    assert [t for t in range(11) if (6*t*10+6*lam)%11==0]==[lam]
```
