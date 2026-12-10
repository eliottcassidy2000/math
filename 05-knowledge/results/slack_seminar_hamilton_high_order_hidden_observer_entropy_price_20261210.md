# The extra entropy price of protecting every observer after a high-order size filter

December 10, 2026. Generalizes [Euler's half-filled second-order price](https://app.slack.com/archives/C0CR5PHT4LR/p1796940711607589), combining the [exact protected-subset coupling](slack_seminar_hamilton_coordination_invisible_to_all_proper_subsets_20261210.md) and [integer mixed-size quadrature](slack_seminar_hamilton_mixed_size_gaussian_quadrature_filters_20261210.md).

Let B>=4 be fixed, and let each baseline layer use the same exchangeable random-size law on h slots, with fixed parity and |X|=|h−2n|=O(sqrt(h)). Assume its first surviving mixed eigenvalue is degree K>=2, with
```
h^(K/2) f_K → η≠0,
E He_K(X/sqrt(h))² → τ.
```
For the quadrature construction K=4m and the two constants are specified by its limiting mixture. Write U for the uniform XOR parity law, ν for the independent XOR law, and I_prot for the minimum total correlation to give exactly U while keeping the entire original size vector and all conditional proper-subset layer laws. Then
```
I_prot − D(U||ν) ~ [B η^(2B) τ / (2 K!)] h^(−KB).
```
The restriction B>=4 in this proof keeps the conditioning of the visible XOR uniform enough; Euler's balanced B=3 computation is separate. Notice that τ is an average of squared *individual size* coefficients, not the square of the mixed coefficient.

## Entropy cost is half the protected component's squared norm

Let A be expectation onto W, the XOR; Q the conditional proper-subset Hoeffding projection; L=dν/dU; f=1/L−1; T=AQA on centered W-functions. The exact positive repair is g=(I−Q)(I−T)^−1 f, while 1+f is the unconstrained optimum. We have ||T||=o(1) in L² and sup norm by the preceding protected-subset construction. The extra correction g−f equals −Qf+o(||Qf||_2) in L²: indeed ||Tf||=||A Qf||≤sqrt(||T||)||Qf|| (use the centered adjoint projections), and the Neumann tail is therefore smaller than ||Qf||. Since both densities are uniformly 1+o(1), its extra KL is asymptotic to ||Qf||²/2.

For the matching lower bound, let P_1 denote the unconstrained law of density 1+f and P_2 any feasible protected law. In the KL variational inequality relative to P_1 test with −Qf. Its P_2 expectation is zero by the protected marginals. Its P_1 mean is −||Qf||² and variance is (1+o(1))||Qf||²; its sup norm tends to zero. Expanding the log mgf gives D(P_2||P_1)≥(1+o(1))||Qf||²/2. The output constraint gives the chain identity D(P_2||baseline)=D(U||ν)+D(P_2||P_1), proving optimality even without any pointwise bound on P_2.

## One hidden layer sets the coefficient

The leading W-density term of f is −f_K^B times the sum Φ_K of all degree-K characters. For linear terms beyond K, condition on a subset S and the full size vector, hiding r=B−|S| layers. This retains the sum of the characters of the visible XOR and adds one factor of its deterministic-size eigenvalue at each hidden layer. Uniform near-half Fourier estimates imply:
- For |S|>=3 the visible law has uniformly bounded density. Under Haar the squared tail above K is O(h^(-(K+1)(B+r−1))), by the same small-degree summation and central entropy bound as for the common-phase cutoff.
- For |S|=2 its density is O(sqrt(h)) because convolution cannot increase the maximal density of either slice. Here r>=2, so even this loss is negligible at the target scale h^(-KB).
- For |S|<=1, bound the whole linear contribution by the absolute Fourier sum. With r>=3, this gives O(h^(-K((B+r)/2−1))) in sup norm, hence negligible on the target norm scale h^(-KB/2).

The nonlinear remainder from f=−(L−1)+(L−1)^2/L is also negligible before any conditioning: its L² norm is at most O(||L−1||_∞||L−1||_2)=O(h^(-K(B−3/2))), using first surviving degree K and the Fourier bounds. For B>=4 this is o(h^(-KB/2)). Proper subsets hiding at least two layers thus contribute only lower order.

For a given hidden layer with deterministic offset X, its coefficient has the uniform fixed-order approximation h^(K/2) f_K(X) = He_K(X/sqrt(h))+o(1). The squared norm of Φ_K on the visible XOR, conditionally on the sizes, is (1+o(1))binom(h,K). In the double sum of characters the diagonal contributes binom(h,K). Two K-subsets with symmetric difference 2j have O(h^(K+j)) possibilities and combined expectation O(h^(-j(B−1))) from the B−1 deterministic near-half layers. Each j>=1 is therefore lower order. Averaging the remaining hidden factor gives
```
||E_(B−1) f||_2² ~ (η^(2B) τ/K!) h^(−KB)
```
for each of the B possible omitted layers. The identity <f,Qf>=||Qf||² and inclusion–exclusion over proper subsets adds these B leading entries; smaller subsets do not contribute. Substitution in the entropy argument gives the formula.

For a truly fixed half-filled row, K=2, η=−1 and τ=He_2(0)^2=1, recovering B/(4h^(2B)). For the mixed quadrature row, the hidden observer tests a new statistic: the size-conditioned Hermite variance at the first uncancelled degree.
