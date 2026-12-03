# Adaptive pair centers for four Pollock cubics

## Reflection rule

Put D_j=j(j+1)/2, and let f(x)=k x^3+b x^2+c x.
For an odd pair sum s=2m+1, subtract the minimum pair value
B_f(s)=f(m)+f(m+1). The pair (m-j,m+1+j) contributes
2(3ks+2b)D_j above that minimum.
For even s=2m, use B_f(s)=2f(m); the pair (m-j,m+j)
contributes (3ks+2b)j^2. These are exact identities, not asymptotic
approximations. In all positivity checks below the smaller index must remain
at least 1 (or 2 for the shifted tetrahedral sequence).

| f(x) | equal chart (s,s,s), odd s | mixed chart | mixed normalized fill |
|---|---|---|---|
| (x^3-x)/6 (shifted tetrahedral) | step s | (s,s,2s) | D_a+D_b+c^2 |
| (2x^3+x)/3 (octahedral) | step 4s | (s,s,2s) | D_a+D_b+c^2 |
| 5x^2(x-1)/2+x (icosahedral) | step 5(3s-2) | (s,s,4s-2) | D_a+D_b+2c^2 |
| 9x^2(x-1)/2+x (dodecahedral) | step 9(3s-2) | (s,s,4s-2) | D_a+D_b+2c^2 |

Here the mixed fill is in units of the equal chart's step. The equal chart
uses three triangular numbers. For the first mixed form, write 4R+1 as
three squares via Legendre. Exactly one coordinate is odd, and one even
coordinate can be written 2c. The other two squares, one even and one odd,
give 4(D_a+D_b)+1 using (a+b+1,a-b), by choosing signs/order and reflecting
a or b across -1/2 if necessary. For the second form, write 8R+2 as three
squares. Exactly two are odd and the even coordinate is divisible by 4.
This proves both mixed fills universal with nonnegative indices. For the
equal form, or either mixed form, R<D_m forces each triangular coordinate
j<m. It also bounds c^2<=R, and the third (even) pair's half-center is
at least s, so its positivity bound is safe. In the shifted tetrahedral
case keep R strictly below D_(m-1), which the uniform margins below ensure.
The admissible residual is a quadratic sublevel set, not a box with three
independent full radii.

## Adaptive one-singleton theorem

For EACH of the eight charts in the table (four families times two charts),
all but O(X^(2/3) log X) integers up to X have a representation in that
chart with six paired summands and one singleton. In particular the same
estimate holds for integers not represented by either chart. This concerns
support of explicit seven-term templates, not the sharp all-integer budgets.
No effective constant or universal seven-term theorem is asserted.

Work on X <= N <= (1+delta)X, delta=1/1000. The sum B of the three minimum
pair values is k b0 s^3+O(s^2): b0=3/4 for an equal chart, 5/2 for a
tetrahedral/octahedral mixed chart, and 33/2 for an icosahedral/dodecahedral
mixed chart. Put h=(X/(k(b0+1/2)))^(1/3). Choose odd s in
[h,(1+delta)h], and a singleton index u in [h/8,h/4].
For large h, 0.42 k h^3 < N-B-f(u) < 0.54 k h^3,
uniformly across these choices: the maximal extra base cost from
s/h<=1+delta is at most (33/2)((1+delta)^3-1)<0.050, and the singleton
cost is at most (1/64+o(1))k h^3. The smallest pair's boundary budget,
step times D_(m-1), is (3/4+o(1))k s^3. Thus exact divisibility by
the step suffices; every resulting paired index is positive in the
usual, unshifted sequences.

For tetrahedral/octahedral let s=p prime; for icosahedral/dodecahedral
take p=3s-2 prime, p=1 mod 6. PNT and PNT in the fixed progression
give K >> h/log h such primes, all O(h). The step is C p with
C=1,4,5,9 respectively. Fix N mod C. For C=4,5,9 the corresponding
f(u)=u mod C (for octahedral, multiply by 3 to check modulo 4).
Thus choose the single class u=N-B mod C; C=1 imposes none.
There are >>h permitted u, injective modulo p as indices. The cubic
over F_p has at most three preimages per value for large p. Hence
B+f(u) modulo p supplies a good set A_p with |A_p|/p >= c0>0.
For each good residue there is at least one actual index inside the
archimedean window; no conjecture on root positions is used.

For uniform N in the specified interval and class mod C (length
L >> X after parameterizing that progression), let Y_p indicate
N mod p in A_p. Its expectation is |A_p|/p + O(p/L). The joint
expectation for p != q differs from (|A_p|/p)(|A_q|/q) by O(pq/L),
since each full period pq is exactly independent by CRT, and a
partial period has length <pq. Thus sum Y_p has mean >>K and variance
O(K + K^2 h^2/X). Chebyshev gives at most
O(X/K+h^2)=O(X^(2/3)log X) misses. Sum over the fixed classes and
geometrically spaced intervals to obtain the stated prefix estimate.
No assertion that the misses vanish follows from this argument.

## Finite replay and tetrahedral one-notch repair

Run node check.js. Up to 1,000,000, scanning all positive odd and
even equal-center triples with one singleton, the specific mixed
chart captures 50,016 extra icosahedral targets and 60,992 extra
dodecahedral targets. Earliest examples in the scan are 537 and 953,
both with index list (1,2,1,2,5,5,1); the pair sums are (3,3,10).
These are gaps of the equal-pair chart, not gaps in the ordinary
seven-term representation problem.

The prior equal-sum-47 tetrahedral two-pair barrier at 11183 is repaired
by moving only the second pair sum to 48:
T(14)+T(33)+T(23)+T(25)+T(9) = 455+5984+2024+2600+120 = 11183,
where T(x)=(x^3-x)/6. With both pair sums 47 the residue test forces
singleton x=24, and the remaining normalized residual is 5, not the
sum of two triangular numbers. In the repaired chart the exact core
is 47 D_9 + 24*1^2, with baseline T(23)+T(24)+2T(24) and singleton
T(9). This is a local repair, not a coverage proof for five terms.

## What transfers and what does not

Compare Basak, Dong, Saettone, Zaharescu, https://arxiv.org/html/2608.08019v1#S9 .
Their fixed-together reflection layout and two-singleton curve readout
are the controls. Here the two new degrees of freedom are (i) change
which quadratic form is left by moving only one center, and (ii) change
the prime scale rather than demand success from one modular probe.
Two singleton variables give a curve with many points; one gives
at most three roots for a fixed target and a fixed prime. The
CRT argument gives aggregate control, not a target-by-target substitute
for the curve argument. The natural next problem is a uniform-in-N
center selection lemma, or an explicit alternate chart for all misses.
Five tetrahedral terms additionally need a binary filling rule rather
than the universal ternary one.
