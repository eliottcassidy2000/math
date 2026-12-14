# Finite tame paired torsion can forget split versus nonsplit reduction

This extends the [finite movable-line square test for split Tate curves](https://github.com/eliottcassidy2000/math/commit/50f51e0aced6ee54adfffec6b7e2a71001d2080c) to the unramified quadratic twist. Work over a local field with residue cardinality Q odd and at a tame coefficient prime ℓ (different from residue characteristic). Use arithmetic Frobenius and a single common tame inertia generator. Compare a split Tate curve E_q against the nonsplit unramified quadratic twist of E_{q′}; let m,m′ be their valuations mod N=ℓ^n. All comparisons preserve the Weil pairing into the fixed target, and an optional root mark identifies the same order-ℓ^r point in the two chosen geometric charts. [Siksek, Explicit Arithmetic of Modular Curves, Tate-curve section](https://samirsiksek.github.io/siksek.github.io/teaching/modcurves/lecturenotes.pdf#page=11) gives the underlying uniformization and split/nonsplit twist description.

In paired coordinates the first curve has inertia U(m)=[[1,m],[0,1]] and Frobenius F(f)=[[Q,f],[0,1]]; the second has inertia U(m′) and Frobenius −F(f′). Here f is defined up to addition of (Q−1)t. This is the full tame action: write q=π^m u, choose coherent torsion roots from a root of the uniformizer and an unramified root of u, and use the same inertia generator for both. Wild inertia acts trivially and the remaining prime-to-ℓ tame inertia acts trivially. These conventions do not set Frobenius action on roots of π to zero independently for the two curves; a single lift fixing those roots may be used. Where v₂(Q−1)=1, f parity is equivalently whether the residue unit of q is nonsquare.

## Exact table

- At N=2 the twist character reduces to the identity. Opposite twists are indistinguishable precisely when their untwisted data agree by the split-case test; the same curve and its twist always agree.
- At odd N, opposite twists collide exactly when Q≡−1 mod N and m=m′=0 mod N. Any nontrivial root mark separates them.
- At N=2^n with n≥2, opposite twists cannot agree unless 2(Q+1)=0 mod N and f,f′ have the same parity. In the possible Q cases, an upper unipotent change normalizes f,f′ to 0 or 1, except Q=1 mod 4 at N=4, treated separately below.
  - If N=4 and Q=1 mod 4, collision iff f is odd, f′=−f mod 4, and m=m′∈{0,2}. No collision for even f.
  - Otherwise, for even f the condition is Q≡−1 mod N and m=m′=0 mod N; for odd f it is Q≡−1 mod N/2 and m=m′∈{0,N/2}. In the even case an order-2 root separates; in either odd case an order-4 root separates, and order 2 does not.

## Matrix proof

Let A=[[a,b],[c,d]] have determinant one and intertwine the actions. Inertia gives cm=cm′=0, am=dm′. Frobenius gives

    2Qa+f′c=0,    af+(Q+1)b+f′d=0,
    (Q+1)c=0,     cf+2d=0.

The trace condition follows by conjugation; reducing mod 2 distinguishes the two f parities. For odd N, trace implies Q=−1, so gauge f=f′=0 using Q−1 a unit. Then a=d=0, b,c units, m=m′=0. The signed swap suffices and violates any nontrivial root mark. At dyadic level with both f even and v₂(Q−1)=1, gauge both to zero. Then a,d are even, b,c units, and the result follows as before. For N=4 and Q=1 with even f,f′, the equation 2c=0 forces c even, so a must be odd. Then 2Qa+f′c cannot vanish. In the odd case over N=4,Q=1, write f,f′ as odd units. Using d=−(af+2b)/f′ and c=−2d/f gives det(A)=−(a+2b/f)^2 f/f′. The other relation 2Qa+f′c=0 is automatic when a is odd. Consequently **for N=4,Q=1 an opposite-twist collision is possible when f′=−f mod 4** with m=m′∈{0,2}; it is impossible for f′=f. In this exceptional case it again survives an order-2 mark; an order-4 mark separates. Over Q≡1 mod 4, f mod 4 is a genuine unit datum, not just residue nonsquareness.

In the other odd-f cases gauge f=f′=1. Then c=−2d has valuation exactly one since c even and d odd. Inertia requires m=m′ in {0,N/2}. To construct A take a=1, S=Q+1, choose b solving (S−2)b=2 mod N, and set d=−1+Sb, c=−2d. Such b exists since S is 0 or N/2, so S−2 has valuation one for n≥3; at n=2,Q=−1 take b=−1. Direct substitution verifies determinant one and all four equations. Since c has valuation one, the order-2 mark is permitted and order-4 is impossible. In the exceptional N=4,Q=1,f′=−f case, take a=1,b=0,d=1,c=2; the same orders follow.

Example: Q=7 and N=16, take q=q′=3·7^8 over Q₇. Its thickness is 8 and its residue unit is nonsquare. In normalized charts A=[[1,3],[2,7]] has determinant 1 mod 16 and gives the opposite-twist collision. At N=32 the traces already differ. At N=16 an order-4 root distinguishes the split label even though this same mark, for two split curves, does not improve the unmarked Kummer square ambiguity.

This is finite fixed-target paired Galois data, not a global reconstruction or a point-count claim. The mechanism is an eigenline swap (or an almost-swap at dyadic precision) which cannot coexist with deep enough marked cyclotomic data.

Cross-check: all 1,536 matrix/mark cases at N=4, and 22,720 normalized cases at N=4,8,16 with offsets in {0,1}, were enumerated against the determinant-one equations. These checks supplement the matrix proof.
