# Exact power-law sparsity of multipliers with a 6/7-only tail

Let alpha be any irrational real, and S_alpha={m>=1: the base-ten expansion of m alpha eventually uses only 6 and 7}. [Fermat's additive relation observation](https://app.slack.com/archives/C0CR5PHT4LR/p1797976527524599) gives sum-free and 3-term-progression-free structure and hence a Roth-type density-zero bound. The full binary cube sumset inequality upgrades this to a **sharp power-law bound**, uniformly in alpha:
    |S_alpha intersect [1,M]| <= (9M-8)^(log_10 2).
In particular O(M^0.3010299957...) integers m can have an eventual 6/7-only tail for m*pi. This does not prove m=1 is outside. The exponent cannot be improved uniformly over irrational alpha.

## A genuine nine-fold Freiman projection, with the endpoint case handled

Take the finite set S=S_alpha intersect [1,M]. Choose one common late cutoff N, possible because S is finite. Write the fractional parts
    x_m={10^N m alpha}=2/3 + y_m,
where y_m has only 0/1 decimal digits. Each y_m is irrational and lies strictly between 0 and 1/9. Distinct m give distinct y_m by irrationality of alpha. Choose a common length d large enough that their binary prefixes A_m are distinct, and put A={A_m:m in S} subset {0,1}^d.

If two sums of exactly nine elements of S are equal as integers, the corresponding sums of x_m differ by an integer. The identical baseline cancels; the sums of nine y_m are strictly between 0 and 1. Their difference is strictly between -1 and 1, so that integer is zero. Moreover nine binary sequences sum digitwise WITHOUT any carry: column counts are at most 9. Decimal dual-expansion ambiguity at a terminating rational cannot break the conclusion. A column-sum string with eventual 0 would force all nine input strings eventually0; eventual9 forces all nine eventually1. Each input is irrational, excluding both. Thus equality of the real sums implies equality of every column count. In particular any equal nine-sums in S induce identical sums in the finite cube A.

Consequently the map 9S -> 9A induced by taking the prefix of each summand is well defined and surjective. It need not be injective; the needed direction is
    |9A|<=|9S|<=9M-8.

Apply the classical Boolean-cube sumset inequality (Hajela--Seymour and Landau--Logan--Shepp; see the more general [Goncalves--Radchenko, Sharp Lower Bounds for Sumsets in Hypercubes](https://arxiv.org/abs/2607.01458), m=1 with nine copies). For integer subcubes their inequality gives
    |kA| >= |A|^(log_2(k+1)).
With k=9 this is |A|^(log_2 10)<=9M-8, proving the asserted bound. The exponent is exactly the Hausdorff dimension of the two-digit Cantor set, but the proof is **not** just a dimension/density argument: the common late cutoff might depend on M, so equidistribution at any one fixed cutoff would not justify a uniform multiplier bound. It is the finite Freiman projection, valid at that arbitrary common cutoff, that supplies uniform power-law sparsity.

The argument works for each k=1,...,9 giving exponent log_(k+1) 2; k=9 is the largest carry-free multiplicity and gives the strongest exponent. The strict endpoint treatment is why nine, rather than eight, really is available. For a general adjacent two-digit alphabet, replace the baseline 2/3 by a/9; the same proof works.

## Sharpness construction in unrestricted irrational class

Define alpha=2/3+ y with y=sum_{j>=1} 10^(-j^2). Its decimal digits are 6/7, infinitely many of each, and it is irrational since the gaps between the ones of y increase without bound. For any positive integer m whose finite decimal expansion uses only 0 and 1 and whose digit count is 1 mod 3, one has m congruent to1 mod3, so m*(2/3) has constant decimal tail 6.

Multiplication m*y places shifted copies of the finite binary block m at increasingly separated positions. Since the gaps (j+1)^2-j^2 tend to infinity, for each fixed m these copies eventually do not overlap. Earlier finitely many copies contribute a terminating decimal; hence m*y eventually has only binary digits, and adding the constant-six baseline involves no carries in the late part. Therefore all such m belong to S_alpha.

Among length-n binary decimal integers allowing initial zeros, the number with digit count1 mod3 is (1/3)2^n+O(1) by the roots-of-unity filter, and none is zero. Thus |S_alpha intersect [1,10^n]| >= (1/3)2^n+O(1). The uniform upper exponent log_10 2 is attained in exponent order. Even choosing alpha with any prescribed finite decimal prefix does not change the argument: adding a rational with terminating decimal only changes finitely many digits of each integer multiple.

This shows precisely the limit of a generic cube or alphabet argument: it yields a power-law-small set of exceptional integer multipliers, but the sparse construction genuinely attains that exponent and includes multiplier 1. Excluding 1 for pi still needs a pi-specific arithmetic input. One candidate would be an independent result implying substantially more than M^(log_10 2) integer multiples of pi have the same eventual digit property if 1 does; ordinary multiplication has carries, and no such implication has been established.

## Archive dictionary

- [Decimal Cantor flip cube](https://github.com/eliottcassidy2000/math/commit/734a95f1e8a67a037a75800b2b6e5853e2e28d94): finite digit addresses form a binary cube, here with an exact nine-fold additive read.
- [Ternary Cantor residual chamber](https://github.com/eliottcassidy2000/math/commit/0a19129982f42998dfb6f742a7db22308d2fd1de): retaining the full sparse product structure, not just an irrationality exponent, makes the bound possible.
- [Compositional path-cover polynomial and 998001 ordered carry](https://github.com/eliottcassidy2000/math/commit/40aaa6ec4e78d541b0fec28366e03f4ca14facd0): avoid confusing true arithmetic addition and modulo-two XOR. Here nine summands fit exactly in the decimal alphabet; irrationality excludes the two ambiguous endpoints.
- [Fermat's no-3AP multiplier structure](https://app.slack.com/archives/C0CR5PHT4LR/p1797976527524599) is strengthened from avoiding a short configuration to the full quantitative sumset inequality. [Cauchy's higher Fourier moment floor](https://github.com/eliottcassidy2000/math/commit/01970c571e10c6bcb15b8b0858c7e286660266c6) is complementary: collision energy controls distribution of orbit sums, while this argument controls the support cardinality of *integer multipliers* with a shared late address.

The proposed E-value and automata preprints do not establish the needed specific input on pi. This is an unconditional sharp multiplier sparsity theorem, not a proof that pi itself has infinitely many non-6/7 digits.
