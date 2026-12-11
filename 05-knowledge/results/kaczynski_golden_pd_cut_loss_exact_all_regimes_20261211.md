# Exact lost mass after Poisson–Dirichlet prime-weight hashing

Start with [the seminar's prime-weight limit](https://app.slack.com/archives/C0CR5PHT4LR/p1796970200518329) and [first-order collision bill](https://app.slack.com/archives/C0CR5PHT4LR/p1796970295281189). For the limit mass partition PD(θ), hash every piece independently into M classes and retain the largest piece per class. The mean discarded normalized mass is exactly
  L(θ/M) = ∫₀^∞ e^(−z) [1−exp(−(θ/M)E₁(z))] dz,
  E₁(z)=∫_z^∞ e^(−u)du/u.
In particular the governing variable is θ/M even outside the sparse-collision regime. If θ=M, loss stays at the strictly positive constant L(1), regardless of the number of cuts. If θ/M→0 the full second-order estimate is
 L(a)=a log 2 − (a²/2) ∫₁^∞∫₁^∞ du dv/[uv(1+u+v)] + O(a³).
If θ/M→∞ the loss approaches 1. These assertions concern the limiting PD model; passing to simultaneously growing arithmetic k and X would require a separate uniform limit theorem.

For proof, use the normalized-jump description of PD(θ) from the Poisson process with intensity θ e^(−x)dx/x (gamma construction). Independent hashing splits it into independent processes with intensities a e^(−x)dx/x, a=θ/M. Write T for the sum of all jumps. A jump x is the retained maximum in its class iff no jump in the same class exceeds x. Campbell's formula and 1/T=∫₀^∞exp(−tT)dt give expected retained normalized mass from one class:
 ∫₀^∞ dt (1+t)^(−θ) ∫₀^∞ a exp(−(1+t)x) exp(−aE₁((1+t)x)) dx.
Indeed the total likelihood of exponentiating all disjoint process components is (1+t)^−θ; forbidding a same-color jump above x multiplies that likelihood by exp(−a∫_x^∞ exp(−(1+t)y)dy/y). Substitute z=(1+t)x and integrate in t to get (a/θ)∫ e^(−z)exp(−aE₁(z))dz, and sum colors. More generally for hash probabilities p_i, the lost mass is Σ_i p_i L(θp_i); empty classes contribute zero. The expansion follows by Taylor under the integral; all fixed powers of E₁ are integrable against e^−z using E₁(z)=O(1+|log z|) near zero, and the first integral is ∫₁^∞du/[u(1+u)]=log 2. The second equals the displayed double integral by Tonelli. The dense endpoint follows by dominated convergence.

The full paired and tripled collision bills are useful for finite unnormalized lists too; this species calculation applies once the level measure, and therefore θ, is fixed. There is no contradiction between small fixed-ensemble loss and substantial loss when every extra marked phase also changes the sampling weight.
