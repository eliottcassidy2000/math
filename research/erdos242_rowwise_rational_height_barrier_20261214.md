# Row-wise rational switching does not beat the Erdős–Straus short-bank slope

**Update:** [Gauss’s universal short Type II count](https://github.com/eliottcassidy2000/math/commit/e1501f012abd1b258115955d2acef891b35a8944) supersedes the multiplicity ceiling below without rational-label assumptions. The pointwise square-divisor partition, the sharp cubic rowwise example and the rational-compatibility graph remain useful as structural statements.

**Restricted theorem for Erdős #242.** Fix integers m ≥ 4, K ≥ 1, H ≥ 1 and a prime p > mK². Suppose that in each row 1 ≤ Y ≤ K, the residue p modulo mY−1 has a nonzero reduced signed rational representative εs/t of height max(s,t) ≤ H. Here ε is ±1, s,t are positive, and t is invertible modulo mY−1. The representative can change arbitrarily from row to row and with K and p.

Let R = floor(2H/(m−1)), B = R²(H+1), and T = min(B,K). The number of unordered Type II solutions with smaller scaled denominator Y ≤ K is at most
```
K + floor(K/m) + sum_{1 <= Y <= T} tau(Y).
```
Each row above B has at most one solution, or two when m divides Y. The error term is Oₘ(H³ log(2H)). In particular the maximum asymptotic slope is 1+1/m even with arbitrary rational switching and growing height H = o((K/log K)^(1/3)). For m=4 this is **5/4**. This theorem does not treat arbitrary primes or prove Erdős–Straus.

## The rays partition their divisibility support

Use [Jiang’s Type II parametrization, Section 6](https://arxiv.org/html/2609.09204v1#S6) and the [fixed-rational square-divisor classification](https://github.com/eliottcassidy2000/each-problem/blob/d8239f57f0f6e857152efc75a0a60d48b1b4bf89/erdos-242/short-type-ii-rational-bank-square-divisor-rays.md). Write Y=ach, with gcd(a,c)=1. The rational congruence gives
```
ta + εsc = j(mach−1).
```
If j=0, then ε=−1 and (a,c)=(s,t), giving the contribution 1 if st divides Y and 0 otherwise. If j is nonzero, divide by Y and use m−1/Y ≥ m−1 to get |j| ≤ R and min(ah,ch) ≤ R. For ah ≤ R, rewrite as
```
c(jmah−εs) = ta+j.
```
A nonzero coefficient gives c ≤ HR+R and Y ≤ B. If it vanishes, both sides vanish, so j=−ta, ε=−1, s=mt a²h, and t=1 by coprimality. The symmetric ch ≤ R branch gives the same conclusion with the rational inverted. Thus above the cutoff a nonzero j requires −mQ or −1/(mQ), with rays indexed by d² dividing Q:
```
Y = (Q/d)c,   gcd(c,d)=1.
```
For a prime power q^e exactly dividing Q, put v = v_q(Y) and k = v_q(d). If k=0 then v≥e; if k>0 then coprimality forces v=e−k. So k must be max(0,e−v), and this choice exists exactly when v≥ceil(e/2). Thus the square-divisor rays **partition** the multiples of Q/u, where u is the largest integer with u² dividing Q. They do not pile up on a row. The stable terms in the active case are exactly
```
1_{mQ divides Y} + 1_{Q/u divides Y},
```
which is bounded by 1 plus the indicator that m divides Y. This pointwise domination covers arbitrary switching; it does not need a rational-consensus hypothesis.

For exceptional rows, Jiang’s divisor bound is pointwise: each a dividing Y determines c in one residue class modulo mY−1 and in the range 1 ≤ c ≤ Y/a, so there are at most tau(Y) solutions. The same rational −m on every row gives the baseline: the nonzero ray has a=h=1 and c=Y, and the zero ray contributes when m divides Y. The progression is admissible since m is coprime to every mY−1; Dirichlet supplies primes above mK².

## The rowwise height cutoff has the right cubic order

Fix m and let a grow. Set s=ma−1, t=ma−2, c=ta+1, and Y=ac. This is a positive rational with j=1, H=ma−1, and Y asymptotic to H³/m². The identity is ta+sc=mac−1. Both gcd(a,c) and gcd(t,s) are 1. The modulus mY−1 reduces to s modulo t and to ta modulo s, so it is coprime to st. Dirichlet supplies the needed prime for this individual row. Thus no uniform o(H³) cutoff eliminates every nonresonant row **in the rowwise statement**; this does not prove matching growth with a low-height label on all other rows.

Example: m=4, a=3, s/t=11/10, Y=93, p=35951, with denominators 9012, 3343443, and 3347900924.

## Fixed-height compatibility: a graph with one almost-spanning component

Compare [Fermat’s independent finite-menu agreement argument](https://github.com/eliottcassidy2000/math/commit/c654d72463bc37f8d992a2d77c8c362f4d2110b4). Join rows if their moduli share a divisor greater than 2H². Adjacent labels agree since the divisor divides the cross-determinant, which has absolute value at most 2H². Choose a prime anchor L>2H² not dividing m. Every row with a divisor d between 2H² and K/L, excluding the lower endpoint, connects to some anchor row: mY′−1 is divisible by lcm(d,L) for some 1 ≤ Y′ ≤ K. Anchor rows all agree.

For fixed m,H, a modulus above 2H² whose prime factors are at most 2H² has a first divisor crossing 2H² of size at most 4H⁴. Thus for large K, the only possible exceptions have bounded modulus or are a prime greater than K/L times a cofactor at most mL. The prime counting bound gives O_{m,H}(K/log K) exceptions.

The order of this error is sharp. Each prime modulus ℓ in (K,mK−1] with ℓ ≡ −1 modulo m is isolated even in the graph joining rows with any common divisor above 1: a second multiple in the window would have multiplier at least m+1. Give these isolated rows residue −1 and the others residue −m. CRT and Dirichlet realize the assignment, and the prime number theorem in arithmetic progressions gives order K/log K such rows. The near-agreement theorem is distinct from the stronger pointwise count.

## Partially labeled windows

If at most E rows have no height-H label, the same upper bound holds with an extra O(E log(2K)) term. Use [Ramanujan’s continued-fraction meter](https://github.com/eliottcassidy2000/math/blob/1980bf7a5efc812c131e4b10d79b9bc8f62392d5/research/ramanujan_erdos_straus_short_type_ii_continued_fractions_prime_banks_20261213.md), also used in [Fermat’s finite-menu partial-label argument](https://github.com/eliottcassidy2000/math/commit/f7ff82c68715c6b4e6d7708bc1fb3a282c90368d). For each row, put D=mY−1 and r=−p mod D in [0,D). After passing to the primitive pair (a,c), write rc−a=jD. Then gcd(j,c)=1 and 0<r/D−j/c=a/(Dc)<1/(2c²), since ac≤Y and m≥4. Legendre's criterion makes j/c a convergent of r/D. Thus the exceptional row has only O(log D) possibilities. This permits E=o(K/log K) unlabeled rows while the height grows as above, without any consensus assumption for the rows that do get labels. No such label coverage is claimed for arbitrary primes.

Exact checks: the single-ray partition was checked for every Q≤160 and Y≤1024 (163840 pairs), and the displayed example was checked by integer cross-multiplication. These checks are supplementary; neither is used in the proof.

## Archive transfers and next gap

- [March divisor/totient telescopes](https://github.com/eliottcassidy2000/math/blob/8e1cf562ee7dc022c6e058da3f32d7ce0aeb2d06/05-knowledge/results/new_telescopes_s90cq.out): separate prime-power local behavior from an aggregate sum. Their numerical prime-run patterns do not bound Type II multiplicity.
- [July composite-modulus runner kernel](https://github.com/eliottcassidy2000/math/blob/cbf0c53a6ce1591ab8f3bc93cc00592c7d3dd834/07-reflections/the-coprime-reduction-shrinks-route-b-to-a-handful-of-runners-kps-S127.md): the actual gcd mark is what removes a branch; here it uniquely decides whether a prime can enter the square divisor.
- [October padding complex](https://github.com/eliottcassidy2000/math/blob/ec3a6fc942b0e4479f8fe6f518e5ec27dad74c11/05-knowledge/results/tournament_padding_complex_20261019/PADDING_COMPLEX.md): a marked witness can make a dimension identity canonical. Here the total totient sum is replaced by an actual unique (d) on each covered row; tournament parity itself does not transfer.

Next: determine what a globally consistent high-height palette can do on the exceptional row layer, or handle primes having no low-height representative for most moduli. Neither follows from a fixed-residue argument.
