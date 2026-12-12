# Infinitely many all-prime generators at the quadratic moving-mark threshold

**Proved in the polarized real-quadratic comparison model.** This removes the finite-certificate caveat in [Euler's M=305 two-flip example](https://app.slack.com/archives/C0CR5PHT4LR/p1797042839148879). More generally, fix any odd squarefree M>1 and even u with u²≡−1 mod M², and put w=(u²+1)/M². There are infinitely many odd squarefree D=c²+1 having M|D for which the slope obtained by flipping exactly the primes in M admits a section generating the marked Frobenius quotient at **every** prime, with

    squared trace norm = (1+w)/2,
    first coordinate → 1/(2M).

In particular M=305 and u=682 give w=5 and exact norm 3 along infinitely many fields, not just a single example.

## Algebra and all-prime generation

The integer w is not a square: otherwise (M√w−|u|)(M√w+|u|)=1, impossible for M>1. Fix a reduced residue class modulo the conductor of the real quadratic character of w on which the quadratic character (w/·) is −1. Take a to be a positive prime in that class, excluding the primes dividing 2Mw, and set c=2Ma−u, D=c²+1, t=√D. Then D=M G(a), where G(X)=4MX²−4uX+wM. For each q|M, G(a)≡−4ua mod q is nonzero, so squarefree D is equivalent to squarefree G(a) on this progression. Since c is even, squarefree D is a fundamental discriminant; every prime dividing D is 1 mod 4.

Write k≡−2c G(a)^(-1) mod M and c'=c+kD/M. The slope c' agrees with c outside M and is its negative at each q|M (and all those slopes are units). The polarized lattice is L_(c')=A(1,c')/t+A(0,1), A=Z[(1+t)/2], as in [Gauss's all-prime criterion](gauss_quadratic_frobenius_global_marked_height_genus_20261212.md). Put r=(uc−1)/(2M), and take the section

    x=a/t,   y=1/2+r/t.

Indeed r−ac'=−D(1+2ak)/(2M), and 1+2ak≡0 mod M because G(a)≡4ac mod M. The quotient (1+2ak)/M is odd. Therefore y−ac'/t=1/2−t(1+2ak)/(2M) belongs to A. Its second coordinate y has trace 1, so supplies a unit for every inert place. At every ramified place the generator test uses a mod that prime, nonzero since a∤D (exclude the finitely many a dividing wM). At all split places the first numerator a is a unit except possibly the rational prime a. That prime is inert because D≡u²+1≡wM² mod a and (w/a)=−1, and at a the trace-one second coordinate supplies the unit. The exact norm identity is
[
 \operatorname{Tr}(x^2+y^2)=\tfrac12+\tfrac{2(a^2+r^2)}D
 =\tfrac12+\tfrac{u^2+1}{2M^2}.
]
The first coordinate tends to 1/(2M).

## Squarefreeness along the inert-prime progression

Here are details of the elementary quadratic sieve in this progression; the analytic inputs are the prime number theorem in fixed reduced progressions and Brun–Titchmarsh, in the standard form used in [Helfgott's squarefree-prime sieve](https://arxiv.org/abs/1112.3820), §2. The cubic theorem is not needed.

At primes q dividing 2Mw, no square obstruction is forced: G is odd; at q|M it is a unit on the chosen progression. For q∤2M, the linear expression c=2Ma−u has unit slope and c²+1 has at most two simple lifting roots modulo q². If q|w and q∤M, then u²+1≡0 mod q, so q≥5 and one can refine the starting residue class to avoid a square provided it doesn't already force one. To avoid fixing too many digits, choose the progression modulo **the conductor of the real quadratic character of w** (or its least common multiple with 2). For odd q in that conductor only the first digit is fixed. If a root occurs there, select any lift except its one Hensel root mod q². The condition on a is still a reduced progression. This also avoids unwanted fixed squares at such primes.

Now let X bound a, and sieve the chosen reduced prime progression against q² for q≤J. Its asymptotic count is c_J X/log X, with inf_J c_J>0: after the finitely many progression primes, each forbidden set removes at most 2/[q(q−1)]. For J<q≤(log X)^2, Brun–Titchmarsh bounds the omitted count by O(X/(J log X)), since q² and the fixed progression modulus have polylogarithmic product. For (log X)^2<q≤X^(2/3), counting all integers a in the at most two root classes gives O(X/log²X+X^(2/3)). Finally if q>X^(2/3) and q²|D, write c²−d q²=−1 with d=O_M,u(X^(2/3)). For fixed nonsquare d, the positive solutions up to c=O(X) are O(log X), uniformly: the ratio of two consecutive ordered solutions c+q√d is an integral-coefficient positive unit of norm 1 and is bounded away from 1 (its rational coefficient is an integer ≥2). Square d gives no positive solution here. This last tail is O_M,u(X^(2/3) log X). First taking J large gives a positive lower density within the inert-prime progression and, in particular, infinitely many required squarefree D.

For M=305, use odd primes a≡2 or 3 mod 5 and exclude a=5,61. The first example is a=3, c=1148, D=1,317,905, k=254. For M=17, u=38, the same w=5 and progression give infinitely many norm-three marks tending to 1/34, beginning with [Parmenides's a=3 example](https://app.slack.com/archives/C0CR5PHT4LR/p1797042889382109). Exact trial division and substitution through a<1000 give 85 examples for each of these two fixed flip products. This does not assert that infinitely many different Pell flip products are squarefree, nor a global absolute-shtuka section theorem.
