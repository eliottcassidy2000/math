# Exact positive-gap lifting for the midpoint Gilbreath reference

[Euler's one-midpoint theorem](https://github.com/eliottcassidy2000/math/blob/201bbf9399a6b2aa83fbe3295e63e7755549bb7a/research/gilbreath-one-midpoint-sign-full-interior.md) constructs the frozen sign pattern positive everywhere except the boundary gate (P/2,0). We lift that reference to a strict absolute-difference triangle, compute its exact least positive integer gap row and its admissibility scale, and isolate the remaining consecutive-prime input.

## Strict integer realizability, with a canonical inverse

Write a row with u differences elapsed as y^(u), positive at every entry. A prescribed sign s_(u,i) means
$$
y^{(u-1)}_{i+1}-y^{(u-1)}_i=s_{u,i}y^{(u)}_i .
$$
These are the same signs as in the all-plus-baseline linear transport: setting x_i^(u)=(-1)^(i+u)y_i^(u) converts the recurrence to s_(u,i)(x_i^(u−1)+x_(i+1)^(u−1)). Signs are strict because every y is positive.

Given any positive next row, start the left primitive at zero, integrate the prescribed signed increments, then translate the whole row so its minimum is 1. Working down from terminal value 1 realizes *every* finite sign tape on positive integer sources. A common dilation realizes the same tape on even sources. For length L the largest entry of a reverse row is at most 1+(L−1) times the previous maximum (more precisely 1+(L−1)M), since its primitive span is bounded by the sum of absolute increments. Thus P! is a simple universal height bound for this finite lifting, not an estimate of actual prime positions.

## One boundary reversal: exact coordinatewise minimum

Let the unique negative sign be at (m,0), 2≤m≤P−1. Before that row is reached in the reverse direction, the positive inverse is prefix summation with first entry 1; hence row m is (2^i). The next row is 2 at index zero and 2^i−1 at indices i≥1. This step is monotone in the row being lifted: for arbitrary positive input v its minimal inverse is v_0+1 at index zero and 1+Σ_(j=1)^(i−1)v_j at index i≥1. All other inverses are also monotone coordinatewise. Therefore with terminal value at least 1 the construction minimizes **every source coordinate simultaneously**, not just one norm.

Put k=m−1. Iterating the positive prefix-sum step k times, using the binomial summation identity, gives the exact minimal source gaps x_0=1 and, for 1≤i<P,
$$
x_i=2^i-\binom{i}{k}+2\binom{i-1}{k-1}.
$$
In particular
$$
\sum_{i=0}^{P-1}x_i=2^P-1+\left(\frac{2m}{P}-1\right)\binom{P}{m}.
$$
At the midpoint m=P/2 the binomial correction cancels exactly. This one marked sign permits the full interior mod-eight span but **does not increase the least total gap span at all** relative to the entirely positive sign tape. At P=8 its unique least row is (1,2,4,9,18,34,64,123), with span 255. At P=16 the span is 65535. These are unconditional positive-integer extremal statements.

## Exact affine-wheel repair and conditional consecutive primes

For any such positive gap row x let D={d_0,…,d_P} be its cumulative offsets, d_0=0. Set
$$
L(D)=\prod_{\substack{\ell\ \mathrm{prime}\\ |D\bmod\ell|=\ell}}\ell .
$$
It is exactly the least integral dilation making the tuple admissible at all primes: at primes not dividing the dilation, multiplication is a permutation of residues; at a dividing prime every offset has residue zero. Only primes at most P+1 can occur in this product. For the least midpoint rows of widths 8,16,32,64 the respective least dilations are 30,6,2310,30030. This is least for the specified affine shape, not over all gap rows sharing the sign tape.

For any fixed admissible dilated template, every omitted integer offset in its span can be forced composite **without** adding a forbidden residue to the candidate prime forms. Choose a separate prime q_j larger than the span for each missing offset j, and solve a≡−j mod q_j by CRT. Let Q be the product of these primes. At those primes none of the designated endpoints a+d is zero, because |d−j|<q_j and d≠j; at primes not dividing Q the admissibility of the forms Qn+a+d is that of the template. Every missing offset is composite for large n. Consequently the admissible-linear-forms prime tuple conjecture (Dickson) would put all the designated endpoints simultaneously on primes infinitely often, making them **consecutive** as a block. The CRT admissibility and the forced composites are unconditional; endpoint primality is not proved. This argument applies separately to any prescribed strict sign tape, not to changing comparisons while holding a single prime-gap input fixed.

Replay of the exact affine repairs:

```python
from math import comb, isqrt, prod
def prime(q):
    return q>=2 and all(q%d for d in range(2,isqrt(q)+1))
for P,wanted in [(8,30),(16,6),(32,2310),(64,30030)]:
    k=P//2-1
    gap=[1]+[2**i-comb(i,k)+2*comb(i-1,k-1) for i in range(1,P)]
    assert sum(gap)==2**P-1
    offsets=[0]
    for g in gap: offsets.append(offsets[-1]+g)
    assert prod(q for q in range(2,P+2) if prime(q)
                and len({x%q for x in offsets})==q)==wanted
    for step in range(1,P):
        delta=[b-a for a,b in zip(gap,gap[1:])]
        assert all((d<0)==(step==P//2 and i==0) and d
                   for i,d in enumerate(delta))
        gap=list(map(abs,delta))
    assert gap==[1]
```

**Archive draws.** The [one-hole Pascal Smith spectrum](https://github.com/eliottcassidy2000/math/commit/56a580753e28f0b92aad68ce6025407f7a197d29) retains a marked missing phase before taking determinant data; here the exact negative-gate location is retained in the binomial correction before summation. The [Zeckendorf credit–debt pair automaton](https://github.com/eliottcassidy2000/math/commit/d3bd7f7496a5d3392aa85676efea3d27f2771f6e) adjusts a one-boundary state without forgetting legality; the monotone inverse with one negative first increment plays that role here. The [composite auto-safe reduction](https://github.com/eliottcassidy2000/math/commit/8326272d3a1e24a9030b8dffae656dbcebe403ae) keeps modular clearing separate from global coverage; here local compositeness of omitted offsets is exact but endpoint primality is distinct.

This lifts a signed reference to positive gaps and to an admissible template. It does not settle Gilbreath's conjecture.
