# Four module digits preserve the primitive anchor lattice and avoid its determinant primes

**PROVED for a positive, repeatable Chan–Pak construction.** Combine the [odd Smith lock on the nine-empty-gap block](https://github.com/eliottcassidy2000/math/blob/a80a941f795120f978025ba899ea4d4698ed4aff/research/shannon-chan-pak-anchor-chain-complete-reset-smith-four-phase.md), [Gauss's nine physical modules](https://github.com/eliottcassidy2000/math/blob/869de5e88cd579bbdbe2e74fb88ab31ddef08cc4/research/gauss-chan-pak-companion-bands-and-module-valued-rung.md), and the [marked quotient concept](https://github.com/eliottcassidy2000/abstract-structures/blob/24b5bd4a3ccb1d7f060fcacffb134184579c145f/abstract-concepts/marked-tournament-dyadic-lock-and-odd-quotient-steering.md). The modular inverse analogy here is used to synchronize four *positive* physical macros, not to undo their growth.

After a nonempty gap, write the live state as (A,0,0,P). Nine empty gaps followed by a module U acts on (A,P) by
```
B(h,f) = diag(h,f) Q,   Q=[[193,230],[230,274]],   det Q=−18,
h=H(U),  f=F_2(U).
```
Append one ordinary vertex to a Gauss module in an ordinal sum. Its h is unchanged and f doubles. In Gauss's order-nine band the new f is 2(33654+2h). The following four choices leave pairwise disjoint odd prime supports apart from the common Q-prime 3:
```
h      padded f        odd factors of h and f, respectively
2399    76904          2399 ; 9613
2401    76912          7^4 ; 11,19,23
2407    76936          29,83 ; 59,163
2411    76952          2411 ; 9619
```
Let Λ be the union of the listed primes. Put E=lcm(2, |GL₂(F_p)| for p in Λ), with |GL₂(F_p)|=(p²−1)(p²−p). Treat E consecutive copies of each B as one letter. Starting from the physical state (1,2) after a singleton positive gap, **every word in these four letters is primitive at every prefix ending at a letter boundary**. Indeed every letter product has first integer Smith factor 1, independent of the seed. After a final single empty gap, the Hamilton count moreover avoids **every prime dividing the determinant of the entire letter product** (and avoids the unused letter primes too). The length E is very large; this is a construction and no efficiency claim.

## Local projections make arbitrary mixing safe

At p in Λ, only its own letter matrix B can be singular. If p|h it has rank one with image the second coordinate axis and trace f·274≠0 mod p. If p|f it has rank one with image the first axis and trace h·193≠0 mod p. Thus B^E is the projection onto that image along its kernel, while all other letter powers are identity modulo p by Lagrange's theorem. Any word reduces to either this projector or identity, never zero. The seed (1,2) is outside the respective kernels: the relevant entries of Q(1,2) are 653 and 778, coprime to their respective listed prime factors. In the absence of the singular letter the seed remains unchanged.

At p=3, odd padding makes f≡h≠0. All B reduce to scalar multiples of Q. The matrix Q mod 3 has rank one, image spanned by (1,2), and trace 2, giving the **same** projector for all four E-powers. The seed lies on its image, so never vanishes. This is the precise place where unpadded modules differ: for unit h their f≡−h, producing a nilpotent reduction of rank one and a permanent divisor after two repeats. Odd padding makes the pair primitive but does **not by itself** fix the final count: the usual terminal read A+P vanishes on the new line (1,2) mod 3.

At p=2, every letter matrix reduces to diag(1,0). At every other prime every matrix is a unit. Consequently the product has no prime dividing all its entries, proving the Smith claim.

The terminal empty gap reads A+2P rather than A+P. This is nonzero on either coordinate axis at the odd letter primes and evaluates to 5 on the unchanged seed; 5 is deliberately absent from Λ. It is nonzero on the 3-line, and odd at 2. The final gap is physical: on a nontrivial strong anchor host the appended anchor points to the old terminal anchor and receives an arc from every other old vertex, so it preserves strong connectivity. Before it, each nonempty stage also remains strong.

## Unpowered hostile word

Padding and choosing units alone do not allow arbitrary mixing. With exactly the same table and no exponent synchronization, the three digits 2401,2399,2401 send the marked pair from (1,2) through (0,3),(6,6),(0,0) modulo 7. Thus mode-switching can manufacture a permanent common divisor even when each single block is primitive and correctly padded at 3. The projector construction explains both the failure and a repair.

This avoids finitely many structural divisors, not all possible factors of the readout. The letters grow the tournament and the count dramatically, and the construction gives no coverage of a prescribed absolute target. It does not prove Chan–Pak.
