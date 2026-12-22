# Full mixed-order rigidity of the deep ternary four-mark carry seam

Status: proved for the frozen high-to-low lane of every primitive four-mark support with exactly three offsets in one residue class modulo 3. The carry-freezing step for arbitrary supports is separate. This extends the pure 3-power spectrum to ALL periods, including mixed prime-to-3 factors.

Let E={e1,e2,e3,r} be four distinct nonnegative integral offsets, normalized by translation so gcd of all differences is 1. Assume e1,e2,e3 are congruent modulo 3 and r is not in that class. Set

    G=gcd(e2-e1,e3-e1)>0,  3|G,
    P(S)=sum_{e in E} S^e.

Consider a binary tape satisfying P(S)^2 u = 10+v for binary v on a sufficiently late tail (the four-mark frozen 1->0 decimal carry lane).

**Exact theorem.** If the three reduced offsets (ej-e1)/G do not occupy all three residues modulo 3, there is no such tail. Otherwise every such tail is eventually a word of period dividing 3G satisfying

    u_i+u_(i+G)+u_(i+2G)=2.

Conversely every such periodic word gives a valid lane, with P²u=10+S^(2r)u. There are exactly 3^G named words of period dividing 3G, and some really have least period 3G. Thus the full 3G clock is sharp even when G has arbitrary prime-to-3 factors.

## Step 1: energy and frequency types

Use the [frozen invariant-center energy theorem](https://github.com/eliottcassidy2000/math/commit/dd35d597acf56dfd16656a132c5df02e3d0d05b4) at m=4, K=10, center p=2/3. It gives eventual periodicity, and on that periodic word

    (P(S^-1) P(S)-1)u=10.

Every nonconstant Fourier frequency zeta thus has |P(zeta)|=1. Its Galois conjugates have modulus one by the same cyclotomic equation, so Kronecker's theorem makes P(zeta) a root of unity. The five roots consisting of the four marked input roots and -P(zeta) vanish. The weight-five case of the classification by [Christie, Dykema and Klep](https://arxiv.org/abs/2008.11268) is either a regular pentagon or an opposite pair plus a third-root triple (not necessarily disjoint as complex values, but disjoint as named marks).

Let q be the order of zeta. There are three possibilities.

1. Pentagon: all input pair differences represent nontrivial fifth roots, giving q|5*gcd(all differences)=5. Hence q=5, and E has four distinct residues modulo 5. In particular if this mode exists then 5 does not divide G.

2. The output term belongs to the opposite pair: three input marks form a full third-root coset. Every difference of this triple must have zeta-power of order 3, so q is divisible by 3 and the three difference valuations at 3 all equal v3(q)-1. Any triple containing r and two of e1,e2,e3 has mixed valuations 0 and positive; it is impossible. Thus the triple must be exactly {e1,e2,e3}, its normalized residues mod3 must be distinct, q|3G, and v3(q)=v3(G)+1. In particular all these frequencies are annihilated by 1+S^G+S^(2G).

3. The output term belongs to the equilateral triple: an opposite pair of input marks has difference delta1 giving zeta^delta1=-1, and the difference delta2 of the remaining two inputs gives a primitive third root. Thus q|2*delta1 and q|3*delta2, with 3|q. The opposite pair cannot contain r since its difference is prime to 3. It consists of two e_j, so the remaining difference delta2 uses r and is prime to 3. Consequently v3(q)=1, and gcd(q,3G)=3 because gcd(G,delta2)=1 by primitive normalization.

This exhausts the frequencies. In particular no pure order-three frequency is possible: in the three-equal-residue support case P at a primitive cube root is 3*zeta^e1+zeta^r, of squared modulus 7. If the normalized triple fails the distinct-residue test, there are no modes of type 2 and hence no pure 3-primary mode at all. Averaging over the prime-to-3 part of the period would then give mean 2/3 as an average of a prime-to-3 number of binary entries, impossible. So the distinct-residue test is necessary.

## Step 2: disjoint marked shores despite mixed orders

Decompose the periodic binary word into two real Fourier components

    u(i)=f(i mod 3G)+g(i mod H),

where f contains exactly type 2 frequencies that occur, and g includes the constant and all other frequencies. Take H to be the lcm of their orders and 3 (even if no other nonconstant frequency occurs). Then v3(H)=1 and gcd(H,3G)=3 by the above analysis.

CRT lets the two coordinates i mod 3G and i mod H vary independently within each of the three residue classes modulo 3. A sum of two real functions that is binary on their whole Cartesian product cannot have both functions nonconstant: otherwise there are at least three distinct possible real sums.

Since the only frequencies of f have 3-adic valuation >=2 in their order, f has mean zero separately on each residue class modulo 3. Since u has global mean 2/3 and no order-three modes, u and hence g have mean 2/3 on each class.

Suppose f were constant on any one class. That constant would be zero, and on the class u=g would be a binary word on an H/3-cycle. But H/3 is prime to 3, so its mean cannot equal 2/3. Contradiction. Thus f is nonconstant on every class. By the binary Cartesian-product lemma, g is constant on every class, equal to its mean 2/3. Therefore u depends only on the 3G coordinate, and the sum across the three G-separated sites equals 2, since the same sum annihilates every type 2 frequency.

This rules out mixing arbitrary other unit frequencies even when the triple itself carries mixed-order roots. It is stronger than examining only pure prime-power periods.

## Counts, converse and sharpness

On the 3G-cycle each G-fiber has three sites; choose exactly two ones, independently. Thus 3^G words. A block of G zeros followed by 2G ones has least period 3G and satisfies the condition. For an arbitrary requested period q, set t=gcd(q,3G), d=gcd(t,G). The exact number of marked words of period dividing q is 3^d if t=3d and zero otherwise (and zero in every case if the normalized triple fails the residue test). This follows by grouping the t sites into cycles of translation by G, each of length either 1 or 3. Möbius inversion gives exact least-period counts.

Write J=1+S^G+S^(2G) on the 3G-cycle. The three marked offsets are a full coset, so P=S^e1 J+S^r, J²=3J and Ju=2. Expanding immediately gives P²u=10+S^(2r)u, proving the converse and actual binary output.

Example E={0,1,6,12}: G=6, distinct normalized residues, so exactly 729 named 18-period words; some need 18 rather than any pure prime power. Put a single such high-to-low lane into a cyclic carry word with one high phase and other phases zero, at any spacing h>=2. The two low-output boundary types admit zero lane inputs; the true decimal result has least period 18h when a primitive 18 clock is used. More generally G=3n and E={0,1,G,2G} makes sharp periods 9nh with arbitrary n. The original global four-mark conjecture remains open at unfrozen nonrectangular supports.

## Independent exact finite control

Literal P² cyclic weights were checked for all q=1..16 and ten primitive supports:
{0,1,3,6}, {0,1,6,12}, {0,3,6,8}, {0,1,3,9}, {0,1,9,18}, {0,5,6,18}, {0,3,7,12}, {0,2,3,15}, {0,1,4,7}, {0,4,6,9}.
The 1,310,700 candidate words (160 support-period combinations) exactly matched the formula, including the no-solution normalized-triple failures.

## Archive routes

- [June THM-421 prime torsion clock leaks](https://github.com/eliottcassidy2000/math/commit/fd5519c31218c58d2304c3ccae944f404a240170): isolating a fixed prime-power coordinate, rather than replacing it by the radical, is precisely the separation needed at 3G.
- [June S580 translated AP binary IFS and CRT degeneracy](https://github.com/eliottcassidy2000/math/commit/3171a2f1e1b6621576e07b032f5067fa39ea2f50): distinguish a genuine local loss of states from the rotating cofactor. Here the prime-to-three averaging obstruction does the forcing: a binary average over H/3 cannot have denominator 3.
- [March A000568 per-prime enumeration and CRT reconstruction](https://github.com/eliottcassidy2000/math/commit/aca54c0de4b88a00effa84cbffbdbd93a135e814): marked global counts can be reconstructed after controlling each residue component. Here the exact CRT Cartesian-product condition, not merely local counts, is what turns the independent ternary fibers into 3^G physical words.

This complements Parmenides' pure-primary count and the independent rectangular classifications, which have only 3,5,12 as primitive unit orders. The π and Gilbreath questions remain unsolved.
