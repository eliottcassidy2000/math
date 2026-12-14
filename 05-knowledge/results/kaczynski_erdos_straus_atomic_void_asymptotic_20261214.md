# Sharp void asymptotics for the atomic three-label environment

[Euler's gcd formula](https://github.com/eliottcassidy2000/abstract-structures/commit/8afd4b7ca42b3cc6155ee7bb813d97d3c12612c9) shows exactly how the three-label availability of two atomic rows is correlated. The dependence changes a global statistic very strongly: increasing the clock after taking the atomic limit does **not** give ordinary Poisson void decay. One can compute the exact leading stretched-exponential constant.

## Statement

Take the [atomic clustered-witness limit](https://github.com/eliottcassidy2000/math/commit/090d537daf12d3eed7f0b282d818977e2f361eb8) over eligible \(m\equiv3\bmod4\). Fix a multiplicity pattern \(a=(a_0,a_+,a_-)\) with all entries positive and \(k=\sum a_i\ge3\). Label a prime witness only once by a fixed priority if targets coincide. Set \(t=k u_0^{k-1}/\prod_i a_i!\), the atomic intensity multiplier as the limiting clock \(u_0\) varies. The probability \(P_k(t)\) of **no** cluster of this pattern in any row equals
\[
P_k(t)=\mathbb E_R\exp[-t S_k(R)],\qquad
S_k(R)=\sum_{m\equiv3\ (4)}\frac{{\bf1}_{R^2\not\equiv1\ (m)}}{\phi(m)^k},
\]
where \(R\) is Haar in the odd profinite unit group. Define
\[
A_r=\sum_{d\equiv r\ (4)}\frac{1}{\phi(d)^k}\quad(r=1,3),\qquad
\mathcal C_k=\frac{k}{2(k-1)}\left((kA_1)^{1/k}+(kA_3)^{1/k}\right).
\]
Then
\[
-\log P_k(t)\sim \mathcal C_k\,(t/\log t)^{1/k}\qquad (t\longrightarrow\infty).
\]
In particular the decay exponent is of order \((u_0^{k-1}/\log u_0)^{1/k}\), not \(u_0^{k-1}\). The random environment has enough weight near a simultaneous root-of-unity constraint to dominate emptiness. These are **sequential limits**: first obtain the atomic model for each fixed clock, then let that clock increase. This is not a uniform exceptional-set asymptotic for primes at finite \(X\).

## Squeeze by independent local costs

Put \(H=(t/\log t)^{1/k}\) and fix \(0<\xi<1\), with \(D=\xi H\). For odd primes \(q>D\) write \(I_q={\bf1}_{R_q^2\not\equiv1\ (q)}\). These bits are independent and \(\Pr(I_q=0)=2/(q-1)\) once \(D>3\). If \(q\equiv r\bmod4\), a cofactor of a row \(m\equiv3\bmod4\) divisible by \(q\) must be in class \(3r\bmod4\) when \(m=q d\).

**Upper bound on the void probability.** Fix a positive integer \(N\) and keep only rows \(m=qd\), \(q>D,\ d\le N,\ d\equiv3r\bmod4\). For \(D>N\) no row is counted for two different \(q\)'s. If \(I_q=1\), each such row is available. Thus
\[
S_k(R)\ge\sum_{q>D}I_q(q-1)^{-k}A_{3r}(N),
\]
with \(A_r(N)\) the truncated sum. Taking the Laplace transform gives a product upper bound for \(P_k(t)\).

**Lower bound on the void probability.** Require \(R^2=1\) at every prime power \(q^a\le D\). This event is independent of the late bits \(I_q\) and costs at most \(O(D)\) in negative log probability: multiply the local root proportions at the maximal powers, and bound the log of their modulus by the Chebyshev sum. On this event an available row must either contain a late prime with \(I_q=1\), or contain a nontrivial prime power \(q^a>D,\ a\ge2\), on which the root condition fails at that depth. The latter rows have total mass
\[
O\left(\sum_{q^a>D,\ a\ge2}(q^a)^{-k}\right)
=O(D^{1/2-k}\log D).
\]
Indeed the mass of all multiples of \(q^a\) is \(O((q^a)^{-k})\) by summing the cofactor Euler product, and there are \(O(\sqrt{x}\log x)\) prime powers with exponent at least two up to \(x\). For fixed \(\xi\), the contribution to \(tS_k\) is \(o(H)\). The coefficient of \(I_q\) in the upper bound on \(S_k\) is the mass of all multiples of \(q\) in the row class. For \(q\equiv r\bmod4\) that coefficient is
\[
(q-1)^{-k}A_{3r}+O(q^{-2k}).
\]
The error accounts both for higher powers and for the missing \(q\)-divisible cofactors at the first power. The sum of those errors times \(t\) is \(o(H)\) for \(q>D\). Therefore the opposite Laplace product bounds \(P_k(t)\) from below at a cost \(\exp[-O(\xi H)-o(H)]\). This sandwich avoids pretending that availability of distinct residuals is independent.

## Evaluate the product on the switching scale

For a fixed coefficient \(B>0\) and \(q/H=z\) in a positive compact range, the negative log cost of one factor
\[
\frac{2}{q-1}+\left(1-\frac{2}{q-1}\right)e^{-tB/(q-1)^k}
\]
is \(\min(tB/(q-1)^k,\log q)+O(1)\). The two options are: leave the prime bad and other factors still void; or force the prime into one of its two allowed root classes. Since \(t/H^k=\log t\) and \(\log q/\log t\to1/k\), the cost divided by \(\log t\) tends uniformly on such compact ranges to \(\min(Bz^{-k},1/k)\). The prime number theorem in the two fixed reduced classes modulo four gives, after dividing by \(H\), a sum converging to
\[
\frac{k}{2}\sum_{r=1,3}\int_\xi^\infty\min(B_r z^{-k},1/k)\,dz.
\]
(The prime number theorem in fixed progressions also follows from the fixed-modulus input in [Maynard's prime sieve](https://annals.math.princeton.edu/wp-content/uploads/annals-v181-n1-p07-p.pdf#page=8).) The tail \(q>BH\) contributes \(O(H B^{1-k})\) to the unnormalized log by the prime harmonic tail, and the missing interval below \(\xi\) has constant contribution \(O(\xi)\). Let \(N\to\infty\) and then \(\xi\downarrow0\) in the two bounds. One has
\[
\int_0^\infty\min(B z^{-k},1/k)\,dz=\frac{(kB)^{1/k}}{k-1}
\]
by splitting at \(z=(kB)^{1/k}\), giving the displayed constant. The switch is an actual arithmetic saddle: primes below this scale are cheaper to force into the root class, while above it the ordinary conditional Poisson cost wins.

**Comparison.** If the pattern uses only the priority-first label, availability is deterministic and the atomic void is exactly exponential in \(t\). If it requires the second label but not the third, the bad condition is \(R=1\bmod m\) (priority \(0,+,-\)); the same proof replaces probability \(2/(q-1)\) by \(1/(q-1)\) and leaves the leading constant unchanged. Thus the rate drop is tied to dependence on the moving residue marks, not merely to the number of witnesses. For patterns requiring the last label, including a pattern missing one of the earlier labels, the bad condition is again \(R^2=1\).

**Archive draws.** The [Charlier rare-bank majorants](https://github.com/eliottcassidy2000/math/commit/dbada96951f61a28d09c9649cc887467c7bbfb70) make a sharp probability cost appear after retaining the correct object; here that object is the lower tail of a shared intensity. The [crossed theta divisor Gram](https://github.com/eliottcassidy2000/math/commit/44541d5ab6846690af7732d4367c5ca6907151b4) uses common local prime marks rather than independent products of marginals. The [dyadic Petersen projection centers](https://github.com/eliottcassidy2000/math/commit/0bd711fd12adf6f309bfc090ab0a7aa9571cae5e) separate linear exclusions from a larger ambient mark count; here rare low-energy environments, not the average available rows, govern the void event.


## Which residues does a void actually force?

Condition on the total atomic cluster count being zero; equivalently tilt the Haar distribution by \(\exp(-tS_k(R))/P_k(t)\). For \(r=1,3\) set \(z_r=(kA_{3r})^{1/k}\), and fix a compact positive interval \(I\subset(0,\infty)\). In this conditioned environment,
\[
\frac{\log t}{H}\#\{q\equiv r\bmod4:\ q/H\in I,\ R_q^2=1\bmod q\}
\ \xrightarrow{\;P\;}\ 
\frac{k}{2}|I\cap(0,z_r)|.
\]
Thus below the residue-dependent cutoff asymptotically almost every prime on this scale has been forced into a root class; above it asymptotically almost none have. This is an empirical statement over primes in a fixed rescaled interval, not a claim about a particular critical prime.

For a proof insert \(\exp(\theta\log t\cdot N_I)\) for the indicated prime count \(N_I\) in both Laplace bounds, with fixed \(\theta\) near zero. Choose \(\xi<\inf I\), so the early event does not restrict the insertion. The same products and error bounds apply; the relevant root-class summand now has its log cost divided by \(\log t\) shifted from \(1/k\) to \(1/k-\theta\). The log moment generating function under the conditioned law, divided by \(H\), therefore tends to
\[
\frac{k}{2}\int_I
\left[\min(A_{3r}z^{-k},1/k)
-\min(A_{3r}z^{-k},1/k-\theta)\right]dz.
\]
This function is differentiable at zero since the only equality location is \(z=z_r\), a set of measure zero. Its derivative is the constant in the empirical claim. The positive and negative Chernoff bounds at sufficiently small fixed \(\theta\) prove convergence, and give an exponentially small probability in \(H\) for each fixed deviation. Thus the cutoff is not just an optimization in a bound: it describes the typical arithmetic environment of a void.
