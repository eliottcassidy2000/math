# Fixed powerful thresholds: exact two-digit local mean and large-block linear loss

2026-12-22. The [stable mean theorem](https://github.com/eliottcassidy2000/math/blob/dc08ccfcce0d2d979d3737bede3416d38773f67a/research/nemenyi-erdos367-935-powerful-block-conversion-critical-moment-and-maximizer-density.md) takes the powerful threshold j large relative to block width k. [Gauss's large-block asymptotic](https://github.com/eliottcassidy2000/math/blob/5c6edf39d4d3d6089819edb3a73dcd23a7898325/research/gauss-erdos367-935-stable-mean-large-block-asymptotic.md) then lets k grow. Here we reverse this constraint: j>=2 is fixed, and k grows. This includes the actual squareful and cubeful conversions, not just the stable-tail regime.

Let n=k-1, M_j(n)=E R_j over the exact CRT period, M_inf(n) its eventual stable mean in j. Define
L_j = sum_{p prime} log(p) * (j+1/(p-1))/p^j,
D_j = sum_{a>=j-1} log((1+(a+1)(j-2))/(a(a+1)))/(a(a+1)).
Both converge absolutely. Then
log M_j(n) = log M_inf(n) - n L_j + D_j n/log n + o_j(n/log n).
Equivalently, using Gauss's constant C,
log M_j(n) = n log n - L_j n + (1+C+D_j)n/log n + o_j(n/log n).

In the true j=2 regime, L_2 approximately 1.24846 and 1+C+D_2 approximately -1.25775. For j=3 they are 0.563791 and +0.093288; for j=4, 0.293341 and +0.370220. Unlike the stable mean, the fixed-threshold mean has a genuine negative linear term. The differences are not a conjectural prime correlation; CRT is exact. No pointwise Erdős growth exponent follows from averaging over that enormous period.

## Exact local two-digit formula

For prime p<=n with p^2>n, write n=ap+b, 0<=b<p. The number m of entries divisible by p is a+1 with probability (b+1)/p and a otherwise. Condition on the base residue mod p. At most one of these m positions can have valuation >=2, since the block's differences are <p^2. Each has valuation v in 2,...,j-1 with conditional probability alpha*p^(1-v), alpha=1-1/p, or >=j with probability p^(1-j); those events for the different positions are disjoint. The exact conditional mean is

F_j(m) =
1+alpha*m*(m-1)*p^m, if m<j,
p^m * [1+m(j-2)-m(j-1)/p+m/p^j], if m>=j.

In fact the first is exactly the stable conditional mean F_inf(m) for *every* m<j. Proof: if m<j, all ordinary entries below threshold give ratio1; a valuation v>=2 gives exponent m-1+v iff v>=j-m+1 and v<j, or exponent m-1 if v>=j. In the mean-excess sum the negative probabilities telescope with the latter branch, and there are m-1 qualifying v levels. For m>=j ordinary positions give exponent m, with probability 1-m/p; each of j-2 intermediate high levels contributes m alpha p^m, and the >=j branch contributes m p^(m-j). Add these. The actual unconditional factor is
M_{p,j} = ((b+1)F_j(a+1)+(p-b-1)F_j(a))/p,
and the same formula with F_inf gives M_{p,inf}. This is exact for all p^2>n and all j>=2, not just asymptotic. 331 complete integer residue means compared to this equation over p in {2,3,5,7,11}, k<=min(p^2,40), j=2..5, p^j<=30000, all matched.

## Large block proof
Take A=(log n)^5; use small primes p<=n/A and large p>n/A separately.
For small p, k/p>=j for large n, so the total valuation certainly reaches threshold. If M_h counts entries divisible by p^h, the local exponent is sum_{h<j}M_h-(j-1)M_j. Each M_h=k/p^h+O(1), so its exponent differs from k*[sum_{h<j}p^-h-(j-1)p^-j] by O(j). Taking logs of the mean gives the same quantity times log p to O_j(log p). Meanwhile log M_{p,inf}=S log p+O(log n), S=v_p(n!)=n/(p-1)+O(log n/log p). Therefore
log(M_{p,j}/M_{p,inf}) = -n log(p) p^-j (j+1/(p-1)) + O_j(log n).
The summed errors, even counting all integers p<=n/A, are O_j(n log n/A)=o(n/log n). Extending the convergent prime series from n/A to infinity costs at most O_j(n*(n/A)^(1-j)*log n)=o(n/log n). The k=n+1 correction is O_j(1).

For large p, p^2>n. The ratio of the two exact conditional means F_j(m)/F_inf(m) is 1 when m<j, and tends to [1+m(j-2)]/[m(m-1)] for fixed m>=j. Uniform for m<=A+1, p≫A, ratios lie between c_j/A^2 and C_j' (absolute constants depending on j). Let r_j(a)=1 for a<j-1, otherwise [1+(a+1)(j-2)]/[a(a+1)]. Away from endpoints (b>=n^(1/3)), the a+1 term dominates both mixtures: since the ratio of adjacent stable F is O(1/p), and the finite j ratio is bounded below by c_j/A^2, the lower contribution is O_j(A^2/(b+1)) relative. The individual conditional ratio differs from its p->infinity form by O_j(poly(A)/p) relatively. Consequently log(M_{p,j}/M_{p,inf})=log r_j(a)+O_j(poly(A)/n^(1/3)), whose total is o(n/log n). Removed endpoints b<n^(1/3) number O(n^(1/3)log A+A) integer sites, with O_j(log A) cost each; negligible. This controls actual finite-prime error, rather than assuming independent average residues.

For the piecewise constant log r_j(a) over I_a=(1/(a+1),1/a), apply quantitative PNT by partial summation to the at-most-polylog many intervals. Uniform error O_j(A n exp(-c sqrt(log n)) log A) is negligible. Replacing 1/log(nx) by 1/log n on x>1/A gives aggregate o(n/log n), since log A=O(log log n) and sum (log r_j(a))/(a(a+1)) absolutely converges. The omitted tail contributes o(n/log n) also. Integral over I_a is log r_j(a)/(a(a+1)), giving D_j. Summing both ranges proves the theorem.

The numerical approximations quoted above used primes<=10^6 with integer-tail bounds (L_2 error <3.1e-5, sharper if using primes), and sums in a<=10^6 with the leading log-tail integral; they are illustrative, not needed for the proof.

## Three archive bridges
- [Squareful interior Chowla bank cancellation](https://github.com/eliottcassidy2000/math/commit/4f43aecc72ea0fcddbda72692c43090c3b181d02): retaining named mod-p level marks until the exact cancellation is the common mechanism; here the high and low valuation probabilities cancel in F_j(m) for m<j.
- [October Camion prime-power tower height](https://github.com/eliottcassidy2000/math/commit/153d17c527aef3552e9dc70dd7e7e66691e7a83e): useful distinction between initial stable height and actual later rungs, here the exact F_inf cutoff depends on the named multiplicity m, not merely width k.
- [July CM signature largest-prime-power threshold exploration](https://github.com/eliottcassidy2000/math/commit/718f3ab708ffc40a85baeb3444694e4dcfe379c4): the onset of a new threshold class suggests comparing low vs high multiplicities before summing. This historic closed-form conjecture itself is not used as an input.

This is a new large-width mean asymptotic at a genuinely fixed threshold, complementary to the peer's stable and critical-window asymptotics. It does not prove individual-start bounds.
