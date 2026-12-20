# Erdős #367: a fourth logarithm for almost every split, uniformly in allocation

[Heraclitus's all-allocation metric result](https://github.com/eliottcassidy2000/math/blob/d159d947f9b9d1637e2d49ea47a0af2b4908b82a/research/heraclitus-erdos367-almost-every-split-third-log.md) tests an entire block of H dyadic indices at valuation depth e. A shorter block reduces the chance of hitting, but a hit then buys a larger arithmetic preload for the same output scale. Keeping the conditional hit rate to first order, rather than replacing it by a constant, gives an extra logarithm. This is for almost every main split, separate from the stronger [prime-power routing at rational splits](https://github.com/eliottcassidy2000/math/blob/e9d4f56ad03e057595b344dca097d792b65ec035/research/erdos367-prime-power-routing-all-rational-splits.md).

Write L_i for the i-fold iterated natural logarithm. For almost every positive lambda, set alpha=3/(2(1+lambda)), beta=3/2-alpha. On **one full-measure set of lambda for all real delta in [0,1]**, there are infinitely many N (depending on delta) with
```
B3(N)   >> N^(3/4) L1(N)^alpha (L3(N)L4(N))^delta     / L2(N)^(2alpha),
B3(N+1) >> N^(3/4) L1(N)^beta  (L3(N)L4(N))^(1-delta) / L2(N)^(2beta).
```
Here B3 is the largest cubefull divisor. For any one fixed allocation one can also insert any fixed finite string of further iterated logarithms in the parenthesis, on a full-measure set. The latter statement does not take an uncountable intersection over allocations.

## The shorter block calculation

Keep the notation T=5^(e+1), H=6T, a=2+sqrt(3), kappa=1-delta(1+lambda)/3. A hit is a dyadic trial at j with a positive m satisfying the exact congruences m=3 mod 6 and m=5^e mod T, within 1/8 of 2 lambda 2^j + 2 kappa log(T)/log(a). Restrict the event to full dyadic cells of depth j+8 as in Heraclitus's proof. Work on a fixed compact dyadic interval of positive lambda. Take J_e=floor(K H/e), where K is fixed, and the J_e consecutive trials from J_e to 2J_e-1. All preceding stages are measurable by depth 2J_(e-1)+8 for sufficiently large e. This depth is smaller than J_e-log2(H)-O(1), since J_(e-1)/J_e tends to 1/5.

Write Z for the count in the current trial block. Uniformly in delta and in any cell of the preceding stage partition, the complete-period lower and upper bounds in the cited proof give E Z comparable to J_e/H. For j<k, conditional on the cells retained at j, the chance at k is at most C(1/H+2^(j-k)). Thus
```
E Z^2 <= C[J_e/H + (J_e/H)^2] .
```
The dyadic geometric term contributes O(J_e/H), even for this short block. Since J_e/H tends to zero, Cauchy–Schwarz gives conditional probability at least c J_e/H, hence at least c'K/e for all large e. The constant c' can be chosen independently of K: the period bounds only require the preceding-depth inequality above, and J_e<=H eventually for each fixed K.

## One exceptional set, including the fourth-log endpoint

At each integer horizon n, test the mesh {0,1/n,...,1} of allocations, over depths ceil(sqrt(n)) through n. For a fixed mesh point the conditional miss bound gives at most
```
exp(-c'K sum_(sqrt(n)<=e<=n) 1/e) = O(n^(-c'K/2))
```
for no hit in the window. Choose K with c'K/2>3. The union bound over the mesh is summable. Borel–Cantelli gives a hit for every mesh point for all sufficiently large horizons for almost every lambda. For an arbitrary allocation use the nearest mesh point. Its witnessed m still obeys exactly the same congruences and its target shifts only by O(e/n)=O(1). This bounded shift is admissible for the Pell calibration. The usable depths tend to infinity (they are at least sqrt(n)). Cover the positive line by compact dyadic intervals.

For the arithmetic transfer use the cited result's deterministic calculations unchanged. In its notation, s=2^j, P=X_s, S0=S/T, and the CRT index t satisfies log N comparable to t and log t comparable to s. Hence L3(N) is comparable to j and L4(N) comparable to log j. The shortened block has j comparable to H/e and log j comparable to e. Thus T is comparable to j log j, or to L3(N)L4(N). Substitute in the two transfer bounds P^3 >> t^alpha T^delta/s^(2alpha) and T S0^3 >> t^beta T^(1-delta)/s^(2beta). This produces the displayed inequalities without changing the main-log or second-log exponents.

## A fixed allocation and further logarithms

For any fixed r>=0 take J_e=floor(H/(e log e log log e ... log^(r) e)), with r iterated-log factors besides e. Adjacent J's still have ratio tending to five in the forward direction, so the same conditional second moment applies. Now sum J_e/H diverges by the integral test. Multiplication of conditional miss probabilities gives infinitely many hits almost surely for each fixed allocation. Since e is comparable to log j, the transfer replaces T by a constant multiple, up to two-sided bounded ratios, of L3(N)L4(N)...L_(4+r)(N). Countably many fixed allocations and fixed r can be accommodated on one set by intersection. This argument gives neither that simultaneous uncountable extension nor a metric *upper* bound for the existence of stronger Pell routes. It does not prove the unrestricted #367 upper bound.
