# Balanced zero-center shell: exact square-root crossover and moderate-deviation carry law

This extends the [uniform rational zero-center tail and ternary tilt](https://github.com/eliottcassidy2000/math/commit/1d6dc7cb56e5d5265852ae591b1162ab27ff7859), where the iid finite-board tail is proved strictly before its linear deadline. The fixed denominator shell is different, because its total number of ones is prescribed.

Let n=t-1 and let B_1,...,B_n be the reverse-time unforced binary bits of a rational center. Define
Z_n=sum_j B_j 3^(B_1+...+B_(j-1))/2^j,
X_t=1/2+(3/2)Z_n.
Fix total h=floor(n/2); this is the actual fixed center denominator 3^(h+1). Put mu=(3/4)ln3-ln2>0 and x=ln y with y->infty.

## 1. Precise square-root crossover

If x/sqrt(n)->a in [0,infty), then
**y Pr(Z_n>y | total=h) -> (1/(4mu)) exp(-a²/(8mu²)).**
For any fixed prefix w of the unforced word, its joint limit after multiplying by y is the same constant times 2^(-|w|) a_w, where a_w=prod_i(3^B_i/2). In particular the conditional prefix law remains iid Bernoulli(3/4), the mod9 bias of X_t remains 4/5 at residue8, and all fixed ternary residue laws from the archived tilted Syracuse series carry over. At a=0 this recovers the modest-height shell transfer; at finite a>0 the real tail constant changes but the conditional ternary law does not.

### Proof: truncation and actual carry conditioning

Fix L=ceil(C x) with C a sufficiently large constant. Choose q in (1/2,log_3 2). Under either fair bits or the balanced shell, the probability any prefix j>L exceeds qj ones is O(exp(-cL)). For the shell use the hypergeometric exponential-moment bound E exp(s K_j)<=(1+(h/n)(exp(s)-1))^j for s>=0, expanding the product and noting the joint-revelation probability (h)_b/(n)_b<=(h/n)^b. On the complementary event the tail of the carry after L is O(exp(-(ln2-q ln3)L)). Choose C so the failure is exp(-2x) or smaller. This permits comparing exceedances at y and y±o(1), both in the shell and the fair census.

We need the conditional imbalance of this L-letter prefix under the fair exceedance. Write S_j=K_j ln3-j ln2. Each one contributes exp(S_j)/3 to Z_L. Hence Z_L>y/2 forces a hit of level h_x=x-ln(2L) (up to an irrelevant fixed constant) by a time tau<=L. Under the fair law the exponential exp(S_j) is a martingale; tilting by it makes the bits iid Bernoulli(3/4), with drift mu. The stop likelihood on tau_h<=L is exp(-S_tau), at most exp(-h_x)=O(L/y), with bounded overshoot. Under the tilted law, for every fixed epsilon>0 the probability that tau_h differs from x/mu by >epsilon x, or K_tau differs from 3tau/4 by >epsilon x, is O(exp(-c_epsilon x)): apply ordinary Bernoulli Chernoff bounds to the early/late hit and all j<=L. Returning to fair measure, these bad cases on the hit event have mass O((L/y)exp(-c_epsilon x)). After the hit, the remaining L-tau bits under the fair law are independent fair bits, so their excess above half is o(x) with the same exponential error for fixed epsilon. Thus outside a set of fair probability O((L/y)exp(-c_epsilon x)),
K_L-L/2 = x/(4mu)+o(x)
on the event Z_L>y. By the archived iid tail with C chosen large, Pr_fair(Z_L>y)~1/(4mu y); the imbalance convergence therefore holds in conditional probability. It also holds jointly when a fixed prefix w is required, since the corresponding iid joint limit is positive.

The exact balanced-shell likelihood of an L-letter prefix with k ones, relative to fair words, is
R_n(k)=2^L (h)_k(n-h)_(L-k)/(n)_L.
Uniformly for L=O(x)=o(n), expanding the falling-factorial logarithms gives
ln R_n(k) = -2(k-L/2)^2/n + O(L/n+L^3/n²).
For x=O(sqrt n) the error is o(1), and R_n(k)<=1+o(1) uniformly. On the fair carry exceedance the main exponent converges in probability to -a²/(8mu²). Bounded convergence gives the shell/fair tail ratio and preserves the joint fixed-prefix limits. Use the truncation squeeze to replace Z_L by Z_n. Since any fixed 3-power residue is settled by finitely many initial ones, the prefix limits preserve the archived residue laws by a further fixed-prefix truncation.

## 2. Exact logarithmic moderate correction

If sqrt(n)<<x<<n, the logarithmic law is
**ln[y Pr(Z_n>y | total=h)] ~ -x²/(8mu² n).**
Use the same L=Cx and likelihood expansion. The O(L/n+L³/n²) remainder is o(x²/n), and on the good imbalance event with fixed epsilon the normalized exponent is between -2(1/(4mu)±epsilon)^2+o(1). The bad fair tail event has relative mass O(L exp(-c_epsilon x)), negligible even compared with exp(-O(x²/n)), since x=o(n). The uniform upper likelihood bound is exp(o(x²/n)). Divide logarithms by x²/n and let epsilon->0. Truncation failure exp(-2x) is also negligible relative to the asserted tail exponent. This gives the exact logarithmic correction, not the full relative prefactor or residue law in the whole moderate regime.

## 3. Exponential threshold rate

For fixed lambda in (0,(1/2)ln(3/2)), the rate of the balanced-shell probability Z_n>exp(lambda n) is -I(lambda) times n in the logarithm, where
I(lambda)=min {ln2 - a H(b/a) -(1-a) H((1/2-b)/(1-a))},
over feasible a,b with 0<=b<=a, 0<=1/2-b<=1-a and b ln3-a ln2>=lambda. H uses natural logs, with the usual endpoint convention. Indeed max S_j, if positive, is attained at a one, and exp(max S)/3<=Z_n<=n exp(max S)/3. Each pair (j,K_j) in the shell has exact hypergeometric probability binom(j,K_j) binom(n-j,h-K_j)/binom(n,h); the maximum over O(n²) pairs determines the exponential rate. Uniform Stirling, and perturbation from a boundary minimizer to strict feasible pairs (possible because lambda is below the maximum), give I.

Strict separation: putting r=b/a,s=(1/2-b)/(1-a), the objective equals (b ln3-a ln2)+a D(r||3/4)+(1-a)D(s||1/2). For positive lambda, equality with lambda would require a positive prefix at 3/4 and remainder at1/2 with total1/2, impossible. Compactness gives I(lambda)>lambda. At lambda=.05 the variational value is about .06908 whereas the fair-board rate is .05 in this range. Thus conditioning truly changes the exponential regime; the square-root crossover above locates its first real effect.

The exact maximum carry in this shell is (3/2)^h-1 (all ones first), by adjacent swaps. Exact integer replay through n=16 verified this and the max-S bounds over 131070 nonempty binary words.

## 4. Audit of the separate iid Gaussian deadline

The marginal deadline is already [Heraclitus's renewal-subtraction theorem](https://github.com/eliottcassidy2000/each-problem/commit/7b6c09099fd8deab25358ee4cff505e821b34161), not new here. Its joint corollary: in the fair (not fixed-total) model, with (mu n-ln y)/(sigma sqrt n)->z, sigma=(sqrt3/4)ln3, fixing any prefix w changes its remaining threshold to (y-c_w)/a_w and the deadline by o(1). Thus
y Pr(Z_n>y,w) -> Phi(z) 2^(-|w|)a_w/(4mu).
Fixed ternary residues again retain the same conditional tilted law; the Gaussian factor changes the mass, not the conditional address. This is distinct from the finite-a balanced correction above.

Archive connections: [zero-center converse/Pascal tree](https://github.com/eliottcassidy2000/math/commit/8d08938c7bf2b979f84f657b18685a965b52c5a1) supplies the exact physical rational carriers; [fixed-total reservoir bound](https://github.com/eliottcassidy2000/each-problem/commit/2cb04aaf0d8305934356f851e1c4fedbac89c074) distinguishes exposed and unexposed letters; [marked-register distinction](https://github.com/eliottcassidy2000/abstract-structures/commit/d5d6e8c89c781b3276bb40d04c506ee4380b767d) separates carrier from quotient. The new crossover comes from the first-hit tilted prefix imbalance, not just comparing marginal binomials. None of these statements is a positive-integer orbital descent or convergence theorem.
