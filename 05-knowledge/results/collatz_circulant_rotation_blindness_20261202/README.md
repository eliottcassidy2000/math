# Collatz steps that disappear inside a prime circulant tournament

The [ordered SCC encoding](../collatz_scc_tournament_rewrite_20261202/README.md) keeps the initial end of the word. The [cyclic offset encoding](../circulant_tiling_product_recovery_20261202/README.md) suggests a different compression: let a multiplier move all positions. This loses an actual increasing Collatz step, even if the tournament has a marked origin. There are infinitely many examples. The first prime order in this chart is **43**; the least possible forward rotation at odd word width is **four**, achieved at order 47. The two minima are different.

## 1. An exact selector for rotations

Use the shortcut T(n)=(3n+1)/2 on odd n. Let X=2^k and L=X−1. Consider k-bit n such that m=T(n) is also k-bit. A left cyclic rotation by r positions, \(1\le r<k\), equals multiplication by \(2^r\bmod L\) on the k-bit values under consideration (neither value is zero or L). Hence the equation for the step to be that rotation is
\[
 Dn=2jL+1,\qquad D=2^{r+1}-3,\qquad
 X/2\le n\le(2X-3)/3.
\]
This is obtained by writing \(2^r n=m+jL\). For r=1, j must be zero and the resulting n=1 is not a same-width step. Otherwise \(D/2<2j<2D/3\), from the displayed interval. Therefore the test is finite and does not enumerate all k-bit words: require \(\gcd(2L,D)=1\) and take the unique candidate \(j\equiv-(2L)^{-1}\pmod D\) in the indicated interval, checking the endpoint inequalities exactly. The resulting n is odd automatically.

For r=2 the interval contains no even integer \(2j\). For r=3 it forces \(j=4\), and integrality requires \(2^k\equiv9\pmod{13}\), i.e. \(k\equiv8\pmod{12}\). For r=4, the possibilities \(j=8,9\) give \(k\equiv23,10\pmod{28}\) respectively. This proves minimal rotation four when k is odd. In particular
\[
 \begin{array}{c|c|c|c}
 r& n&k\text{ progression}& p=2k+1\text{ progression}\\\hline
 4&(16\cdot2^k-15)/29&23\bmod 28&47\bmod 56\\
 5&(40\cdot2^k-39)/61&21\bmod 60&43\bmod120
 \end{array}
\]
The second line uses \(j=20\), \(2^{21}\equiv39/40\pmod{61}\), with 2 of order 60 modulo 61. The bounds on n hold throughout both positive progressions. In the first line m has exact 2-adic valuation 3 (reduce n modulo 32); in the second it has valuation 2 (reduce n modulo 16). Thus both families even hide the change from odd to even. There are infinitely many primes in each displayed progression by [Dirichlet's theorem](https://math.mit.edu/classes/18.785/2018fa/LectureNotes18.pdf).

## 2. A real step becomes an origin-preserving isomorphism

For p=2k+1 prime and k odd, choose a generator h of the square subgroup of \(\mathbb F_p^\times\). Since −1 is nonsquare, \(\{h^i,-h^i\}\) for \(0\le i<k\) are exactly the opposite address pairs. Encode a k-bit word b by the skew support
\[
 S(b)=\{(-1)^{b_i}h^i:0\le i<k\},
\]
indexing bits from the least significant. The adjacency rule is \(x\to y\) when \(y-x\in S(b)\). A rotation by r sends \(S(b)\) to \(h^rS(b)\), and \(x\mapsto h^r x\) fixes the origin. Thus every statistic of the origin-marked tournament is identical on the two ends of these increasing steps. A strict rank based on that state cannot see the move.

At p=43 take h=9. The concrete step is \(1{,}375{,}181\to2{,}062{,}772\); the rotation is five and the multiplier is \(9^5\equiv10\pmod{43}\). There is also a distinct rotation-12 example at p=43: \(1{,}276{,}883\to1{,}915{,}325\), with both values odd. Exhausting the selector of §1 for all odd widths below 21 finds only the width-19 rotation-13 hit, at the composite order 39. This certifies the minimal prime order 43 for the chart. At p=47 take h=2: the rotation-four example is \(4{,}628{,}197\to6{,}942{,}296\), with multiplier 16.

The even-image families give a failure of deterministic compression as well as strict ranking. If both are regarded as one origin-marked state, the odd representative's next board has the same order; the even representative's next board has one fewer digit and hence two fewer vertices. At the smaller width we can use any skew chart on \(2(k-1)+1\) vertices, for example the signed offsets \(1,\ldots,k-1\), even without a prime order. No choice of that smaller chart erases the difference in orders.

## 3. The missing phase costs more than one bit

For the rotation-four family \(\gcd(n,2^k-1)=1\), because \(29n=16(2^k-1)+1\). No nontrivial rotation can fix the word: it would imply \(2^k-1\mid 2^r-1\) for \(0<r<k\). Exactly \(s_2(n)\) of the k distinct rotations are canonical k-bit positive inputs (the leading bit is one). Those inputs all give the same origin-marked tournament. In the progression \(k=23+28t\),
\[
 s_2(n)=13+14t=(k+3)/2 .
\]
Indeed \(n_{k+28}=2^{28}n_k+138845925\), and the appended 28-bit block has 14 ones. Thus an auxiliary tag that recovers the primitive input in this observer fibre needs at least \(\lceil\log_2((k+3)/2)\rceil\) bits in a fixed-length encoding.

Two distinct **ordered basepoints** give a clean graph repair: pin 0 and 1 individually. [Burnside's prime-degree theorem](https://arxiv.org/abs/math/0310200) places a prime-order circulant tournament's automorphism group inside the affine group; double transitivity is impossible because the two directions of an ordered pair are distinguished. Its translation group is therefore its unique Sylow p-subgroup. Any isomorphism between two charts conjugates these translation groups, so normalizes the standard translations and is affine. Fixing 0 and 1 forces the identity, which then determines every bit. Knowing the origin alone does not do this. The second pin is a vertex address, not just a one-bit flag.

## 4. The other failure mode: faithful tournaments with unfaithful counts

The [two nine-path strong five-vertex cores](../tournament_prime_factor_classification_20261201/README.md) instead give an injective tournament encoding whose Hamiltonian count is blind to all internal digits. Use outgoing masks \((20,1,2,7,14)\) and \((14,12,8,16,7)\) as the two SCC types, and ordinally join them in binary order. They are not isomorphic (the first is prime and the second has a three-vertex module, or check the 120 permutations in the replay), and both have exactly nine directed spanning paths. The ordered SCCs recover the whole word, while the path total is \(9^k\).

In the circulant example the **entire origin-marked class** loses an edge of the arithmetic dynamics. In the ordinal example the class is faithful but the scalar Hamiltonian count is not. These are different obstacles to a proof. Pinning the cyclic phase or retaining the ordered SCCs repairs the state; finding a well-founded rank or a covering family of descent rules is still the mathematical problem.

Run the accompanying replay for the finite selector exhaust, the multiplier certificates, the phase count and exact counts on the nine-path cores.
