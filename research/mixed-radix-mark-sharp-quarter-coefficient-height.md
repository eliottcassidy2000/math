# The integral mixed-radix mark has sharp coefficient scale M/4

The [weighted carry construction](https://github.com/eliottcassidy2000/absolute-shtuka/blob/5ba00f8446c87054405f12a9761d182552cc3b93/sources/bombieri-lang-weighted-carry-one-integral-mark.md) supplies one integer polynomial generating the exponent image over every prime, with coefficient ℓ¹-norm at most 2M. In the same weighted monomial model the uniform sharp leading bound is instead
```
M/4 + O(M/log M).
```
Here M is the largest coefficient in the exponent row after dividing by the gcd and absorbing signs. There are actual binary-radix rows where the optimum is M/4+1/2. This measures the cost of one lift, not the source's general height estimate.

## The carry makes a divisor row

Carry low digits upwards while an exponent at X_(i−1) is at least D_i. This is independent of the integer coefficients as a rewriting rule on exponent vectors; it produces the unique mixed-radix expansion, and decreases degree. Thus a row selected by a total-degree cap includes its canonical monomial. At the numerical evaluation (X_i=c_i X_{i-1}^{D_i}), carrying multiplies the coefficient by (c_i). Its absolute value therefore never decreases and the original absolute value divides the final one. The canonical coefficient is maximal. After dividing by the row gcd, every entry divides M, and M itself is present. This is where the bound improves on a general primitive coefficient row.

## The signed walk

If M=1 or the row contains 1, take the corresponding monomial. Otherwise discard M for the construction (it is a multiple of every remaining entry, so it does not help the gcd). Let a be the smallest entry. All remaining row entries are at most M/2 and generate the cyclic group modulo a. Their signed residues give a connected vertex-transitive graph. A path from 0 to 1 of length k≤floor(a/2) exists: every intermediate distance layer from 0 has at least two vertices, since otherwise its sole vertex would be a cut vertex. A connected vertex-transitive graph has no cut vertex (a leaf of any spanning tree is not a cut vertex, and translate it). The path gives a signed sum B with (|B|≤kM/2) and (B≡1\pmod a); correct by ((1-B)/a) copies of a. This produces a single lift on exactly the original degree window, with norm at most
```
floor(a/2) + floor((floor(a/2) M/2 + 1)/a)
    ≤ M/4 + a/2 + 1/a.
```

For normalized entries d dividing M, their gcd being one is equivalent to the coindices M/d having lcm M. All coindices are ≤M/a, so (\log M≤\log\operatorname{lcm}(1,\ldots,\lfloor M/a\rfloor)=O(M/a)). For completeness, the log-lcm increase from n to 2n is at most log binomial(2n,n): each prime power in (n,2n] adds its log-prime to the valuation count in the central binomial. Dyadic summation gives the linear bound. Thus a=O(M/log M) and the stated coefficient estimate follows. Signs can be transferred back to the chosen monomial coefficients, and no prime-specific pivot has been selected.

## Sharp leading constant, and sparse versus cheap

Take two binary carries with (c_1=2,c_2=p) for an odd prime p. At E=6 and degree cap 3 the monomials (X_1X_2, X_0^2 X_2, X_1^3) have coefficients (8p,4p,8), with gcd 4. The normalized row is ({2p,p,2}). In any equation (2x+py+2pz=1), (m=y+2z) is odd, so (|x|≥(p-1)/2) and at least one coefficient on a p-multiple is needed. Equality comes from (m=y=1) and z=0. Thus the exact minimum is ((p+1)/2=M/4+1/2): a lift using just two monomials can still have large coefficient height.

For comparison, one can always guarantee a support of at most (1+\omega(a)) by keeping the monomial at a and, for each prime dividing a, one row entry not divisible by it. Apply the same cost construction to that subset: it is still a primitive divisor row (the coindices still have lcm M, even if M itself is not retained). This support bound is sharp in actual binary carries. With distinct (c_i=p_i) for (1≤i≤k), use (E=\sum_i 2^i) and degree cap k+1. The monomials consist of the canonical binary word and the k words obtained by reversing one carry; every binary carry changes degree by one. Normalizing gives ({P,P/p_1,\ldots,P/p_k}), (P=\prod_i p_i). A global primitive mark must select each of the k one-carry words, whereas a fixed prime can select one. Here the smallest entry has k−1 distinct prime factors. This is a literal one-carry realization of the separate [Ferrers support issue](https://github.com/eliottcassidy2000/absolute-shtuka/blob/03d94859d0ad4f32e9f67a1078bb10d6a328f0c8/sources/ferrers-marked-integral-carry-exact-erasure-support.md), not a claim that small support implies small coefficient height.

These results give a constructive common mark and an asymptotically optimal height scale inside the monomial test. They do not identify the general Lean size filter with degree or prove the global arithmetic height bound needed by an absolute shtuka.
