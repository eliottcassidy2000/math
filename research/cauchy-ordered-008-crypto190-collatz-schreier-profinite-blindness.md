# Ordered cycle 8/223 — the Collatz pentagon is blind in every finite quotient

[000190 pinned source](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000190-one-relator-membership-undecidable): read intro, reversible-network idea, counter-machine theorem, one-relator construction overview, cycle construction including the exact nonmembership action, and boundary. No independent Lean build. The source constructs an explicit RAAG A(C5) subgroup that records the basin of a Collatz-type map g in marked conjugates; it even gives the six-generator construction for the original shortcut Collatz on the integers. Here we identify a new **complete finite-quotient obstruction**, and strengthen the halting example to a computably indexed class of words all indistinguishable from members by finite images.

## General periodic-port lemma
Use the source's notation: A(C5)=<a_0,...,a_4 | [a_i,a_(i+1)]=1> (indices cyclic), p(j,N)=a_0^j a_1^N. For g(i+mk)=c_i+m_i k, m_i>0, m_0=m, the subgroup H imposes
```
P(j,N)a_2=P(j,N+m_j)
P(0,i+mk)a_3=P(i,c_i+m_i k)
```
on right cosets P(j,N)=Hp(j,N). It also marks a_4 at a selected basin root N_*. The source proves the exact equivalence between a_1^N a_4 a_1^-N∈H and N reaching N_* when the basin is invariant under g in both directions of each edge.

In any finite quotient phi let P'(j,N)=phi(H)phi(p(j,N)). The period h of P'(0,N) in N is finite and positive. The period is the same on every j-line because a_0 commutes with a_1 and acts bijectively. The displayed a_3 identity maps a sequence with least period h/gcd(h,m) bijectively to one with least period h/gcd(h,m_i). So
```
gcd(h,m)=gcd(h,m_i) for every branch i.
```
Moreover define the marked predicate F(N) by whether phi(a_4) fixes P'(0,N). It is periodic mod h, is true at N_*, and by commutation of a_4 with a_0,a_3, satisfies F(N)=F(g(N)) for all N. These are necessary conditions at *every* finite image, not merely a particular congruence quotient.

## Collatz consequence
Take source's actual shortcut g(2k)=k, g(2k+1)=3k+2, m=2, {m_i}={1,3}, N_*=1. The period lemma gives gcd(h,6)=1. Every residue mod h has both an even and an odd lift. Thus F on Z/h is invariant under both x↦x/2 and x↦(3x+1)/2. These are bijective modulo h, so F is invariant under A(x)=2x and B(x)=3x+1 and their inverses. In affine composition (A B A^-1 B^-1)(x)=x+1. Hence F is translation invariant and F(1) is true: F(N)=true for *every* integer N.

Therefore every marked word a_1^N a_4 a_1^-N belongs to the profinite closure of the source's six-generator H, whether or not N reaches 1. For instance N=-1 is a fixed point outside the basin, yielding an explicit word outside H but inside its profinite closure. No finite quotient image can prove a positive integer fails to reach 1 by separating its corresponding marked word from H; nor does membership in all finite images certify positive convergence. This is not a proof or disproof of Collatz. It rules out one sharply specified finite group/Schreier proof route.

## Halting result with every query hidden from finite quotient tests
Let E be any undecidable c.e. subset of nonnegative integers and choose the c.e. set
```
Delta = {n : n is not a positive power of 2} union {2^k:k in E}.
```
Delta is undecidable and intersects every infinite arithmetic progression of nonnegative integers. Use the source's general counter-machine theorem (part a) to recognize Delta on raw input n; we do *not* assume a two-counter machine recognizes arbitrary raw inputs. With k counters, encode their values as powers of distinct primes p_1=2,p_2,...,p_k. The same ratio construction gives g(i+mk)=c_i+m_i k with m=d*product(p_l), d the number of states, and m_i=m*rho for ratios p_l,1/p_l,1. Append clearing loops at halting; add an unreachable decrement-2 state if needed to ensure a branch m_i=m/2. The goal with all counters zero is N_*=d+q_halt; input n is N_n=d*2^n+q_in. The source's pentagon membership proof applies to **any** positive-slope piecewise-affine g with invariant basin, explicitly as stated after its nonmembership action. Hence word w_n=a_1^{N_n}a_4a_1^{-N_n} belongs to H exactly when n∈Delta.

Fix any finite quotient phi. By the period lemma with branch m/2, the 2-primary part of h divides d. The sequence N_n modulo h is therefore periodic from n=0: on the 2-part its variable term vanishes, and on the odd part powers of 2 are periodic. For every n there is an n'∈Delta in the same exponent residue class, so F(N_n)=F(N_n')=true. Since phi was arbitrary, *every word w_n lies in the profinite closure of H*, but membership in H along this computable family is undecidable. This is stronger than merely noting that an undecidable membership subgroup is not separable. The result is a source-dependent group-theoretic halting reduction, not an automorphism tower stabilization theorem or a finite-seed construction.

## Archive links
- [September one-out-edge affine systems](https://github.com/eliottcassidy2000/math/commit/b35f091b5605e8b065fd749a8e9014a75e50051c): retain the two forward affine branches, not just their parity labels. In a finite quotient the branch labels cease to distinguish lifts, leading to the explicit translation commutator.
- [August marked six-sheet Schreier incidence](https://github.com/eliottcassidy2000/math/commit/5f1f3248887aed2d7ec15ed09593a12c851d1b05): factor-orbit incidence shadows can forget actual generator action; the period lemma prices the original named coset-line ports, not the anonymous quotient.
- [Finite-dual LRC loss ledger](https://github.com/eliottcassidy2000/math/commit/7551de9bc38a33dccc2e907a79cc99eec26f8f0b): raising a quotient cutoff does not recover explicitly lost interface data. Here all finite quotients lose the same basin bit, not just any one finite resolution.
- [Prior ordered 189 result](https://github.com/eliottcassidy2000/math/commit/802d90c14c87b98a40725cadf9063b2ec65e2c4c) established a different all-finite-quotient blindness via perfect two-relator groups; the new obstruction occurs inside a fixed RAAG and a fixed finitely generated subgroup, with word membership rather than group triviality. Both illustrate why finite quotient observations are not enough for certain halting encodings.

No external repository writes, and no claim of a proof of original Collatz.
