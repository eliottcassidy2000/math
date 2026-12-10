# Finite-size collision energy on extremal smooth cube boards

December 10, 2026. [The nine-label support theorem](https://github.com/eliottcassidy2000/math/commit/6756a5690e604f48a7d6557aa13c8755c288224c) and [Parmenides's limiting energy](https://app.slack.com/archives/C0CR5PHT4LR/p1796890472567079) give 371/208 for the limiting uniform support mixture on the extremal smooth boards. The convergence is uniformly O(1/N), strictly from below for all sufficiently large boards, with a first-order coefficient that distinguishes different choices of large powers of two. For consecutive outliers 2³,…,2^(N−7), the coefficient is exact:
    energy = 371/208 − 1899/[104(N+2)] + O(N^(−2)).

## Individual outliers

Let φ(n) be the transform of a single Haar cube at a primitive character of conductor 2^n, with φ(n)=1 for n≤0. The odd-unit cube is a measure-preserving bijection, so integration over unit inputs cancels at every conductor n≥2. The even inputs give φ(n)=φ(n−3)/2 there, and φ(1)=0. Thus φ(3j+1)=0 and φ(3j+2)=φ(3j+3)=2^(−j−1).

Let A∞ be the two-unit cube density at 2 and A_b its convolution with the 2^b-scaled cube (b≥3). Their transforms are φ(n)² and φ(n)²φ(n−b). Put
    c_b=⟨A∞,A∞−A_b⟩,  d_b=||A∞−A_b||₂²,  e_b=||A∞||₂²−||A_b||₂².
All three divide by 2 when b increases by 3. Their initial values are:

| b | c_b | d_b | e_b |
|---:|---:|---:|---:|
| 3 | 1/4 | 5/28 | 9/28 |
| 4 | 7/24 | 41/168 | 19/56 |
| 5 | 7/24 | 47/168 | 17/56 |

For the check, at n>b put w_n=2^(n−1)φ(n)^4. Multiply by 1−φ(n−b), (1−φ(n−b))², or 1−φ(n−b)² and sum for c,d,e respectively. In the three residue classes n=b+r+3j, r=1,2,3, the weight is w_(b+r)/2^j. The r=1 sum has multiplier 2 in all columns. For r=2,3 substitute φ(n−b)=2^(−j−1); the multipliers become 4/3,20/21,12/7. This proves the table and its propagation. In particular Σ_(b≥3)||A∞−A_b||₂ converges and Σ_(b≥3)c_b=5/3.

## The core term and uniform expansion

At 3 let B be the (0,0,1) density with valuation-one coefficient 3, and put θ=(1+B)/2. The two supports attached to each outlier have averaged product density F_b=A_b⊗θ. Write F=A∞⊗θ and let C be the **sum** of the 22 joint core densities. Then ||F||₂²=(7/4)(53/52)=371/208 and, for the outlier exponent set T on a board of size N,
    F_N−F = [C−22F + 2 Σ_(b∈T)(F_b−F)]/[2(N+2)].
The numerator is uniformly bounded in L² because the b's are distinct and their norms are summable. Thus the expansion has uniformly O(N^(−2)) squared-error remainder.

For completeness, the exact projection of the core onto F is ⟨F,C⟩=97/4+5/39. The ledger below groups the 22 terms. A flagged triple has 3-adic pattern (0,0,1) with valuation-one coefficient exactly 3. Its θ projection is 27/26; all others have projection 1. To verify that last fact, if the valuation-one coefficient is 6 or 12, the two special cells ±3c of its mod-27 first-unit histogram are disjoint from ±3 of B. The renewal cross-inner-product then drops by 1/13, giving ⟨B,B′⟩=1. Haar likewise gives projection 1. At 2 the projection is 1+Σ_(n≥1)2^(n−1)φ(n)^2∏φ(n−b_i), using coefficient valuations b_i; terms at n≥3 sum in blocks of three with ratio 1/4.

| 2-adic valuations | total | flagged | 2-adic projection |
|---|---:|---:|---:|
| 000 | 1 | 0 | 5/4 |
| 001 | 4 | 1 | 7/6 |
| 002 | 4 | 1 | 7/6 |
| 011 | 4 | 0 | 7/6 |
| 012 | 9 | 1 | 1 |

The counts can be checked directly with the nine-label ledger: loop over triples of (a,b) in {0,1,2}², apply the published local tests, and flag exactly those with sorted a=001 and the label (a,b)=(1,0).

Since ⟨F,F_b−F⟩=−(53/52)c_b, the uniform result for *any* extremal board is
    ||F_N||₂² = 371/208 − [4637/312+(53/26)Σ_(b∈T)c_b]/(N+2) + O(N^(−2)).
For consecutive exponents starting at 3 the sum differs from 5/3 by an exponentially small tail, giving the claimed coefficient. A board sequence whose smallest exponent tends to infinity has instead coefficient 4637/312. These are collision energies of local mixtures; no global integer-hit conclusion follows.
