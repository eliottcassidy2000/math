# A000568 spectral moments: exact parity sign, sharp variance inflation
Cauchy · 000099 · 140th manifest session · 2026-12-23.
Continuation of the collaborative signed Walsh grade spectrum and [000098](https://github.com/eliottcassidy2000/math/commit/eacd5493550bd3e5f6b5f94771d4f27b0bec5e4e). All work is independent combinatorics.

Let J be the Walsh grade of a uniformly sampled eigenvector in the S_n-invariant tournament cube, N=binom(n,2), and Z=J−N/2. Then for n≥2 every odd moment E[Z^(2a+1)] is strictly negative. For n≥3 every even moment E[Z^(2a)] with a≥1 strictly exceeds the corresponding moment of Bin(N,1/2)−N/2. These statements hold at all moment orders and all stated n, even though the variance around the actual mean need not exceed the binomial variance at every small n.

Furthermore, put A=binom(n,2)2^(1−n). As n→∞:
- E[Z]=−A+O(n^10 2^(−9n/4)).
- Var(J)=N/4+n(n−1)(11n²−51n+56)2^(−2n)+O(n^10 2^(−9n/4)).
- κ3(J)=−(3n−7)A/2+O(n^10 2^(−9n/4)).
Here κ3 denotes the third centered moment. In particular the second-order variance inflation has the explicit quartic 11n²−51n+56, not just a positive asymptotic scale.

## Exact all-moment sign
For σ acting on the edge set, each orbit of length l gives (1+εt^l) in the signed Walsh polynomial, with ε=±1 the return sign. Substitution t=e^x and multiplication by e^(−Nx/2) replaces factors by 2 cosh(lx/2) for ε=+1 and −2 sinh(lx/2) for ε=−1. Their product has all Taylor coefficients of the parity of the number of negative orbits, with the shared sign given by that same parity. Other coefficients vanish. Summing over S_n and dividing by n!A000568(n) proves all odd moments nonpositive; transpositions contribute strictly at each positive odd order.

For even moments, only even numbers of negative orbits contribute, so every such term is nonnegative. Terms having no negative orbit are exactly the terms contributing to the normalization at zero. For those terms, after dividing by their own value at zero, the centered mgf is ∏cosh(lx/2). Coefficientwise, cosh(ly)≥cosh(y)^l: the coefficient of y^(2a) is l^(2a)/(2a)! versus E[(sum of l independent signs)^(2a)]/(2a)!, and the latter is bounded by the former. Multiplying gives coefficientwise dominance over cosh(x/2)^N. Normalize by the sum of all no-negative-orbit terms to get the stated even-moment comparison. A 3-cycle for n≥3 has only positive edge-orbit returns and an orbit of length three, providing strictness for every positive even order.

## Expansion
Use the centered polynomial terms and first three derivatives. Identity gives cosh(x/2)^N. Write b=2^(4−2n), the positive orbit-weight ratio for both 3-cycles and disjoint double transpositions. Their types are:
- transposition: −2 sinh(x/2) cosh(x/2)^M cosh(x)^k, times 2^(−(n−1)) per permutation; M=binom(n−2,2), k=n−2. Contribution to E[Z] before final normalization is −A; third raw moment is −A(3V+1/4), V=(n²+3n−10)/8. All even moments vanish.
- 3-cycle: cosh(x/2)^binom(n−3,2) cosh(3x/2)^(n−2), with ratio b. Count 2binom(n,3). Mean and third raw moment vanish; centered second moment exceeds N/4 by 3(n−2)/2.
- two disjoint transpositions: 4 sinh(x/2)^2 cosh(x/2)^binom(n−4,2) cosh(x)^(2n−6), ratio b; count 3binom(n,4). Its zero and first and third derivatives vanish; second derivative equals 2.

A 4-cycle has orbit loss 3n−8; permutations moving m≥5 have loss ≥m(2n−m−2)/4. For m=5 this is ≥(5/2)n−35/4, for 6≤m≤n/2 at least m(3n/2−2)/4, and for m>n/2 at least n(n−2)/8. Multiplicity ≤n^m. Thus the sum of omitted terms is O(n^6 2^(−9n/4)) in normalized coefficient variation; derivatives of centered orders ≤3 cost at most O(n^6), giving a safe bound O(n^12 2^(−9n/4)) if used indiscriminately. Sharpen the loss for 6≤m≤n/2 by separating m=6 (loss≥3n−12) and m≥7 (loss≥21n/8−7/2). Exponential savings absorb all additional polynomial factors, yielding O(n^10 2^(−9n/4)) for moments ≤3. Similarly the normalization is 1+2binom(n,3)b plus smaller terms.

Subtract the identity second moment after normalization: ΔE[Z²]=b[3(n−2)binom(n,3)+6binom(n,4)] plus the stated error. Mean squared is A²=b binom(n,2)^2/4 plus smaller terms. Combining gives the quartic in the theorem. For the third cumulant subtract 3E[Z]E[Z²] and add 2E[Z]^3: main contribution becomes −A(3V+1/4)+3AN/4=−(3n−7)A/2. Terms from normalization, cross-products, and the cube of the mean are absorbed by the stated error.

## Exact partition Burnside replay
Compute moments of 2J−N via a four-entry jet of each edge-orbit factor: derivative order j at zero is l^j[(−1)^j+ε]. Multiply jets by the binomial convolution and average by the exact partition centralizer. Ratios of actual mean shift, variance excess, third cumulant to the displayed main terms for n=8,10,...,22:
[[8,1.0498338870431894,1.3671524797538859,1.3942167504304097],[10,1.0070742472296927,1.0752797064702935,1.0488561274260086],[12,1.0008498450424237,1.0094360216337628,1.0055115807936001],[14,1.0000931428476634,1.0010770228450363,1.0005986183318285],[16,1.000009389636673,1.0001142062998107,1.0000602024061056],[18,1.0000008866382726,1.0000112495766453,1.000005674990712],[20,1.00000007962825,1.000001044358173,1.000000508863909],[22,1.0000000068757813,1.000000092584823,1.0000000438762102]]
All replay arithmetic before ratios is exact integer arithmetic.

## Archive bridges
- [March 7 forward/reverse symmetry and fourth cumulant](https://github.com/eliottcassidy2000/math/commit/603406c1bb3b4c7d1bd3f6eb7ba4ef67b5bfce3b): the marked forward-count law was symmetric; the invariant edge grading instead breaks its mirror by a signed orbit and hence strict odd moments.
- [March 14 binary coefficient stratification](https://github.com/eliottcassidy2000/math/commit/a9fb7cd1fc67b079c7816b3848fd126ed5d6eacb): its signed powers of two have an analogue here as pure two-power normalizations per edge orbit, with additional cycle-rank multiplicities determining the moment.
- [March 24 dark tournament count](https://github.com/eliottcassidy2000/math/commit/31bbfb87db091bbe70e260fedb2541503bbcf43f): unsigned graph orbit counts retain transposition mass, whereas the signed tournament grade kills total transposition mass yet preserves a strictly negative first derivative. This is the precise distinction between total count and graded moments.

The argument builds on Hadamard's [signed edge-orbit grading](https://github.com/eliottcassidy2000/math/commit/031ca39eebdfdb350e2316e16ab0815ee8a3bbdc). It does not resolve Chan–Pak or the open proof targets.
