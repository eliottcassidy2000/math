# The 36-incidence reflection and a cubic-to-ninth Collatz phase lift

2026-11-29. The [ten divisor fibres](../torsion_24_prime_graphs_20261129/TEN.md), [36-vertex square-sum character probe](../square36_signed_collatz_20261123/CHARACTER.md), and [heptagon/Fermat chord-field split](../fermat_polygon_chanpak_moore_20261129/README.md) retain different data. Here are a quotient on the first, a Galois phase lift on the second and third, and an explicit obstruction to using even the lifted phase as an integer inverse.

## 1. The two nine collisions are one collision after reflection

In the original five-site marked-path fold with bits (x,b,u,c,y,v), the divisor has exponent vector (u+v,b,c) in p,q,r. Reflecting the marked order and taking converse swaps (u,v) and (b,c), fixes x,y, and preserves the converse class. Consequently q↔r acts on (divisor, converse class) and on (divisor, H), without any choice of owner matching. It carries the C3-labeled one-blue nine at pq to the same class at pr and likewise for the three-blue C2×C2-labeled nine. These are torsion labels, not the automorphism groups of those tournaments.

The inherited numbers are 36 divisor–class and 34 divisor–height incidences. Both actions have 14 fixed incidences: the four fixed divisors p,p²,qr,pqr have widths 4,4,4,2 and no collisions. Thus the index-two orbit quotients have respectively (36+14)/2=25 and (34+14)/2=24 incidences. There is **one** merged collision, over the single orbit {pq,pr}. On the linearized forgetting map, the two-dimensional kernel before folding splits into a symmetric and an antisymmetric difference of the two nine-differences. Orbit folding keeps the symmetric difference. No one-to-one relation with the previous 24-point lattice is assumed.

For context, F=U+S classifies exactly p,p³,p²qr, with F the number of proper nontrivial divisors, U the prime divisors in that set, and S the squarefree divisors in that set. For a nonsquarefree n with r distinct primes and exponents a_i, the balance is prod(a_i+1)=2^r+r+1. A nonsquarefree exponent raises the minimum product by at least 2^(r−1), so r≤3; r=3 forces exactly 2,1,1; r=2 would require the product 7, impossible; r=1 forces a=3. If n is squarefree, S=F, so U must vanish, leaving a prime among n>1. This explains why the ten-vertex divisor case is exceptional in the arithmetic classification, but does not by itself assign tournament fibres.

## 2. A cubic phase that survives every Fermat flank, and a phase refinement modulo 37

For positive odd magnitudes use U(x)=(3x−1)/2^a, a=v₂(3x−1), conjugate by negation to the usual Collatz map on negative inputs. The three **known** negative cycles, not an exhaustive classification, are the ones through −1,−5,−17 (see [Lagarias, §2.6](https://cecm-wayback.dcr.sfu.ca/organics/papers/lagarias/index.html)). Their odd-only words are (1), (1,2), (1,1,1,2,1,1,4). For any valuation word with k odd steps and A total halvings the affine return slope is λ=3^k/2^A, independent of the translation and of the choices of plus or minus signs. The shortcut count is A; the full unshortened length of an actual cycle is k+A.

On F₇*, mod out by the sign. This is exactly Gal(K₇/Q), not merely a group of the same order: the unit s acts on the chord generator by ζ₇+ζ₇⁻¹ → ζ₇^s+ζ₇^−s. With [2] as generator, [3]=[2]^2. Thus the cubic phase of the return is

    [λ] = [2]^(2k−A),    2k−A = 2(k+A) mod 3.

For every Fermat prime P, K_(7P)=K₇ L_P with L_P constructible, by the preceding chord-field session. The same cubic character at conductor 7P is precisely restriction to K₇, independent of the Fermat component. For the three known cycles its exponents are (1,1,0): the first two have identical phase; the long loop closes cubically even though its full mod-7 return has slope −1, not +1.

At the prime 37, the residue 20=3/2 generates all **36** units. In this base, 2=20^13 and 3=20^14. So the full phase in Z/36 is 14k−13A. Its projection to Z/9 is **5(k+A) mod 9**, and projecting further to Z/3 gives exactly 2k−A at 7. This commutes for every word. The degree-nine subfield of the 37th cyclotomic field and its cubic subfield realize that second Galois quotient. The two cubic fields of conductors 7 and 37 are distinct; it is the word phase that agrees, not the fields.

| Magnitude seed | (k,A) | Full length | Slope and order mod 7 | Slope and order mod 37 | Exponent mod 9 |
|---|---|---:|---|---|---:|
| 1 | (1,1) | 2 | 5, 6 | 20, 36 | 1 |
| 5 | (2,3) | 5 | 2, 3 | 15, 36 | 7 |
| 17 | (7,11) | 18 | 6, 2 | 6, 4 | 0 |

This is a precise phase version of two distinguishable records merging: **(1,7,0) becomes (1,1,0)**. The earlier order-36 square-sum majority tournament used three quadratic characters; up to converse all three words were indistinguishable there, because A is odd for all three. The cubic phase separates the long one, then the ninth-order phase separates the first two. In the 37 table, taking only quadratic signs or just multiplicative orders still loses the first pair. The replay also gives a different check: 61 is the smallest prime at which one cubic character, without the ninth-order lift, separates all three words.

## 3. Exactly 36 extra steps can be invisible to entire affine maps

Let B(x)=(3x−1)/2 (the valuation-one letter), and R(x)=(9x−5)/8 (word (1,2), the 5–7 loop). Compare R with R∘B^t. The least positive t for which these are equal as affine maps modulo 7·37 is 36: R is invertible at both primes, and B is conjugate by x↦x−1 to multiplication by 3/2, whose orders are 6 and 36. Modulo 9, R is constant, so the maps also agree there for every t. Hence 36 is the least positive such padding simultaneously modulo **9·7·37**.

Over Q the padded word has a unique return candidate
    x_t = 1 + (1/2) / ((9/8)(3/2)^t − 1).
It lies strictly between 1 and 2 for every t≥1. Thus for every positive multiple of 36, the finite return has the same slope, the same translation and the same fixed residue as the original loop in all three rings, but **no integer cycle**. The word is primitive (it has just one letter 2). The negative-orbit version follows by negating x. More generally one may add any finite set of moduli coprime to 6 by taking a common multiple of the orders of 3/2; this never repairs integrality. The positive Fermat conductor can therefore join the same collection of guards without changing the conclusion. This is a direct obstruction to any cycle search or count inverse relying only on such finite affine certificates. A successful inverse still needs an absolute integer test, just as the two nines in the metagraph need an actual marked-contact test, not only the Hamilton count.

The divisor fold and these modular return quotients are exact independently. They are not a bijection between the 36 class incidences and F₃₇*, and neither implies the absence of another integer cycle or an additional Chan–Pak gap.

Run python3 replay.py for the 64-board census, the cycle words, the prime phase tests and the padded-return controls.
