# A marked Chan–Pak tower reaches every compatible residue at every modulus

**PROVED, modular attainment only.** The [Chan–Pak conjecture](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17) requires an *exact* odd directed Hamilton-path count. This note removes all finite congruence obstructions in a small, already physical tower grammar, extending its [dyadic residue theorem](https://github.com/eliottcassidy2000/math/blob/c4d23750e44d9805930ccabe3f237edadfd694f4/research/chan-pak-asymmetric-middle-gluing-and-marked-three-count-recursion.md). It uses the automorphism-tower distinction between a reversible quotient and an irreversible lift: a pair of marked counts moves invertibly modulo the odd part, but the actual positive lift can never undo growth. Compare [the stable quotient of a finite automorphism loop](https://github.com/eliottcassidy2000/math/blob/3e0623e56f136ff0f37728b4561f2cfc7c8fe65a/research/collatz-automorphism-loop-stable-retract-and-affine-obstructions.md) and the [marked tournament gluing index](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/matrix-tournament-gluing).

**Theorem.** For every finite modulus N≥1 and every residue compatible with an odd integer, there is a strongly connected tournament whose Hamilton count has that residue. One may restrict to the named three-register B,C,D grammar, and use only C and D after a fixed short seed. This also covers any compatible finite list of simultaneous congruences, by CRT.

## A two-coordinate reversible marked rung

Use the physical states (h,k,e) and maps from the asymmetric gluing note. In particular, C maps (h,k,e) to (h+2k,2h+2k−e,k), and D maps to (h,2k,0). Apply D^t then C with t≥1. It sends the pair column (h,k) to
```
A_x (h,k)^T,    A_x=[[1,x],[2,x]],   x=2^(t+1).
```
The old e has been deliberately reset, not assumed reconstructible. Every macro ends in a strong tournament (C), and its named mark remains able to reach all vertices by the inherited construction. Its determinant is −x, a unit modulo any odd modulus M. Thus the pair is primitive at every odd prime once its seed is.

## Lock the dyadic quotient without losing odd primitivity

Write N=2^v M with M odd, and take r=max(3,v); for v<3 choose any odd extension to r bits. In the table, words are traversed left to right from the singleton:
```
wanted h mod 8    seed        (h,k,e)
1                 DDC         (9,10,4)
3                 BCBDC       (155,186,62)
5                 DC          (5,6,2)
7                 BCBDDC      (279,310,124)
```
All four pairs are coprime and have v₂(k)=1. Once bits below j≥3 are correct, append D^(j−2)C only if bit j needs toggling. Here x=2^(j−1), so xk has valuation j and k'=2h+xk still has valuation 1. Thus every dyadic bit is reached with odd primitivity intact. From here on use only x with exponent at least r; every such move fixes h mod 2^r.

## Odd quotient steering

Modulo M, two allowed macros A_{2^r}, A_{2^(r+1)} generate as a **positive monoid** their finite matrix group: any inverse is a positive power. Their quotient A_{2^r}^−1 A_{2^(r+1)} is D₂=diag(1,2). Hence the group also contains A=A_{2^r}D₂^−r=[[1,1],[2,1]]. In the next identities products use ordinary matrix order, so when implemented one applies the rightmost factor first. Write a=A^−1 and d=D₂^−1. Direct multiplication gives
```
A D₂ a a d A = [[−1,−3],[0,−1]],
A d  a a D₂ A = [[−1,0],[−6,−1]].
```
Their squares give the shears U=[[1,6],[0,1]] and L=[[1,0],[12,1]], only in the quotient; to realize them use positive physical macro words as above.

If 3|M, first arrange h at its desired residue mod 3 and k=1 mod 3 using a power of A. Indeed A⁴=−I mod 3, so its orbit on any nonzero vector has length 8, exhausting the eight nonzero pairs. If 3∤M this step is unnecessary. For every prime ℓ≥5 dividing M, the pair is primitive, so when k=0 mod ℓ choose a power of L making k nonzero; when k is already nonzero take exponent 0 modulo that ℓ. One exponent satisfies these prime-level prescriptions by CRT. This leaves k a unit modulo M, since L does not change it mod 3. Now powers U^b send h to h+6bk and keep k fixed. The target lies in that coset because gcd(6k,M)=gcd(3,M) and the mod-3 condition was set first. All these words are implemented by the same dyadic-locking macros, so they do not undo the previously selected bits. M=1 needs no steering.

## Exact-count boundary

No formal quotient inverse is an actual count-decreasing step: each physical macro raises h by xk>0. Thus this theorem supplies witnesses to every finite modular projection of the exact spectrum, not one fixed witness at an arbitrary prescribed absolute height. The natural next construction test is a physical carry that controls the overshoot while keeping the two-register seam. Notably, any proposed proof of an omission based solely on congruences cannot exclude the grammar globally; it must also bound height or word length.
