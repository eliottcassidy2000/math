# Complete prime-power summand counts for the five shifted solid-number families

This extends the [27–125 trace-unit Pollock/Fermat comparison](https://github.com/eliottcassidy2000/math/blob/65d48ef18e2c698431ae867a9d7eee7713d1dd70/research/27-125-trace-unit-orthogonality-petersen-pollock-fermat.md) and [Euler's local 27 and125 calculation](https://github.com/eliottcassidy2000/math/blob/7b5002a939f67b658e0941fab04ce3297d58efe6/research/euler-27-125-marked-trace-and-pollock-lift.md). It is a complete *local* classification at every prime. It does not imply positive integer representations within a cubic-height window.

Use the usual solid families T=n(n+1)(n+2)/6, C=n³, O=(2n³+n)/3, I=(5n³−5n²+2n)/2, D=(9n³−9n²+2n)/2. An entry in the table is the smallest number of summands that covers every residue modulo every power of the named prime, allowing arbitrary positive integral indices (which can be made distinct by adding periods). The count need not be minimal at modulus p alone.

| prime | T | C | O | I | D |
| --- | ---: | ---: | ---: | ---: | ---: |
| 2 | 1 | 2 | 1 | 1 | 1 |
| 3 | 1 | 4 | 1 | 2 | 1 |
| 5 | 2 | 2 | 2 | 1 | 2 |
| 7 | 2 | 3 | 2 | 2 | 2 |
| every other prime | 2 | 2 | 2 | 2 | 2 |

In particular the exact local modulus budgets agree with the Pollock tetrahedron/cube/3-dimensional family distinctions; they do not prove the conjectural global counts 5,9,7 etc.

## 1. A general depressed cubic with nonzero linear coefficient

For p>3, consider f(x)=a x³+b x+c over F_p with a,b nonzero. Its off-diagonal collision locus is x²+xy+y²=−b/a, a nonsingular conic with p−χ(−3) total ordered points. The diagonal points count d=0 or2 according as −b/(3a) is nonsquare or square. Each critical point in the latter case gives a distinct critical value with one double root and one simple root. Thus there are exactly d fibers of size two, and each contributes twice to the ordered distinct collision count. Every other nonsingleton fiber has three roots and contributes six. So

    6 N_3 + 2d = p−χ(−3)−d,
    |image f| = p−2N_3−d = (2p+χ(−3))/3.

The count is independent of whether the cubic has critical points! All attained residues have a **simple** preimage: the critical value in a double-root fiber has its second distinct root, and b≠0 excludes triple roots. Therefore Hensel lifts every attained residue modulo p to every higher precision. Since |image|>p/2, the translate-intersection argument gives two summands for every residue mod p, and every chosen residue pair has a regular preimage to lift modulo all p^k. One cannot cover even F_p with just one because |image|<p. This extends the earlier no-critical-point proof: the Fermat nonsquare trace-unit condition gives unique branch behavior at each preimage but is not needed for the two-summand coverage.

Moreover for any residue target there are at least

    2 |image f|−p = (p+2χ(−3))/3

ordered image-residue pairs. Each has a regular input pair, and each such pair yields exactly p^(k−1) choices in the lifted equation modulo p^k by freely choosing the first input lift and uniquely solving the second in its residue class. Thus this many p^(k−1) gives an explicit lower bound on the number of regular residue lifts of a two-summand target.

Now T after shift n+1, O directly, I after shift n−1/3, and D after shift n−1/3 all have nonzero cubic and linear coefficients when p>3 except the leading coefficient of I at p=5. At p=5 I(n)≡n and I'(n)≡1, so it is a p-adic bijection. Explicit shifted linear coefficients (before unit denominators) for I,D are 1/3 and −1 respectively. This proves the four noncube columns for p>3.

## 2. The binary and ternary degenerate charts

T on n=2j gives (4j³−j)/3, derivative odd and mod2 equal j, thus bijective at two. On any n=c+3j it is affine bijective mod3 with derivative (3n²−1)/2 a unit at three. O has unit derivative mod2 and mod2=n; on n=3j it is 18j³+j, bijective at three. D is simply n mod3 with unit derivative. For odd indices n=2j+1 the two remaining charts at two are

    I(2j+1)=20j³+20j²+7j+1,
    D(2j+1)=36j³+36j²+11j+1.

Each is affine bijective mod2 with odd derivative. Therefore all four noncube families are covered by one summand at two. At three, I(n)≡n(n+1)², misses 2, and the attained 0 and1 have regular representatives n=0 and1. Two image residues cover all of F3, and Hensel lifts through the regular representatives. This reproduces the prior ternary counts 1,4,1,2,1.

## 3. The cube exceptions 3 and 7

One cube never covers Z/p² for any prime, since valuation1 cannot be a cube's valuation. For p≠3 with p≡2 mod3 the nonzero residue cube map is bijective (including p=2). Any target mod p can be expressed as two cubes with at least one unit term (use a pair of opposite units for zero). The unit derivative of that term permits lifting modulo all p^k.

For p≡1 mod3, p>=13, use the smooth projective curve X³+Y³=t Z³ for t nonzero. By the Hasse bound for this genus-one curve, it has at least p+1−2sqrt(p)>3 points. At most three are at infinity, hence there is an affine solution; at least one input is a unit, so every higher lift exists. Zero again uses opposite units. Thus two cubes suffice at every such p>=13. At p=7 the residue cubes are 0,±1. Two miss residues ±3; three cover every residue and may always use a unit, so three are exactly required. This also clarifies why the degree-seven Moore rung is an exceptional local cube clock independent of the Fermat-five Petersen rung.

At p=3 cubes modulo9 are 0,±1; three miss ±4, whereas four cover all residues with at least one unit input (zero can use 1 and −1). For k>=2, adjusting that unit input by 3^(k−1)t changes its cube by 3^k times a unit times t modulo 3^(k+1): the first derivative is 3u² and the higher terms vanish at the requested depth. This inductively lifts every residue beginning modulo9. Hence four is exact for the whole power-of-three tower.

## 4. Global modular consequence and the boundary

Apply the local constructions and the Chinese remainder theorem to indices, taking one extra digit at 2 or3 where a divided polynomial requires it. Integers satisfying the residue conditions can be made arbitrarily large and positive, or distinct, by adding a common multiple of all input moduli to separate indices. Therefore **two tetrahedral, two octahedral, two icosahedral and two dodecahedral summands cover every residue modulo every positive integer**, and four cubes do so. The counts are sharp as uniform modular budgets, e.g. modulo5 for T,O,D, modulo3 for I, modulo9 for cubes. This statement is purely modular: controlling the real cubic magnitudes and avoiding additional summands remains necessary for actual Pollock.

The fivefold trace/orthogonality construction identifies a specific no-critical-point shell, while the general cubic collision calculation shows why the local coverage survives even when that shell is singular (because each double-root value has its own simple preimage). This is precisely the marked alternate-chart repair demanded by the earlier gluing program, not a proof that only five Fermat primes exist.
