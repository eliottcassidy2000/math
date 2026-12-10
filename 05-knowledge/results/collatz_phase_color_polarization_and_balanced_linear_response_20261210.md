# Balanced phase colors have a quadratic cut law

December 10, 2026. For the [mod-27 transversal census](https://app.slack.com/archives/C0CR5PHT4LR/p1796884555218849), if the chosen color erases the start at both one and two odd branches, then the mixed and complement tests at total budget two are automatic. This is not a peculiarity of the five finite orbits. It follows from an all-depth statement: **a phase mark that erases at one odd branch has identically zero linear response around the uniform branch weight, at every odd budget**.

Let \(L=2\cdot3^{a-1}\), take a time window \(K=\operatorname{lcm}(d,L)\), and use \(U:x\mapsto x/2\), \(V:x\mapsto(3x+1)/2\) acting by pullback. In this note all operator identities are on functions modulo constants, so they describe exact differences between the outputs from two starts. Give the odd branch in phase \(t\pmod d\) weight \(z+\epsilon w_t\), where \(w\) is a fixed array. Assume its [single-odd weighted histogram](collatz_balanced_phase_lifts_second_budget_recovers_memory_20261210.md) erases the initial residue. Then for the marked ordered product \(P\),
\[
 \boxed{P(z,\epsilon)=I+O(\epsilon^2)\quad\text{as a polynomial identity in }z,\epsilon.}
\]
Here \(O(\epsilon^2)\) means exactly divisible by \(\epsilon^2\) after subtracting \(I\), not an asymptotic estimate. The statement is valid for any time-period phase shift; for nonnegative weights it applies to ordinary budget counts. In the linear-response proof it suffices directly to posit the balancing condition below, so signed weight arrays with that condition also work.

## Why a one-branch balance annihilates every linear response

Write \(T(z)=U+zV\). By the [unphased fixed-budget clock](https://github.com/eliottcassidy2000/math/commit/99207f284caa2c69a764092b0d05c05fe6022930), \(T(z)^L=I\) on the quotient, for every \(z\). Differentiating the marked product at the uniform schedule gives a sum of the form
\[
 \frac{\partial P}{\partial\epsilon}(z,0)
    =\sum_{j=0}^{K-1}w_{j\bmod d}\,T(z)^j V T(z)^{K-1-j}.
\]
The chosen convention for ordering can reverse the indexing, which does not affect the argument. Its operator factor is periodic in \(j\) with period \(L\). Hence at the level of residues \(u\bmod L\), the weights combine into
\[
 S_{u\bmod G}=\sum_{\substack{0\le t<d\\ t\equiv u\ (G)}}w_t,
 \qquad G=\gcd(d,L).
\]
This is the same alias sum that appears in the single-odd address histogram. Single-odd erasure says precisely that this histogram is invariant under addition of 3, which is equivalent to \(S_{u\bmod G}\) depending only on parity of \(u\); on each sign class, adding multiples of 3 traverses the entire unit fiber, whose exponent step is 2.

It remains to see that summing the \(L\)-periodic operator factor over either parity gives zero. Mark the two parities independently, using time period \(d'=2\). Since \(3\nmid2\), the [phase-resolved identity](collatz_phase_resolved_budget_clock_and_three_divisibility_plateau_20261210.md) says that the alternating two-variable product is \(I\) over exactly \(L\) steps. Differentiate in the corresponding parity variable at the uniform point. This gives the required zero parity sums (the extra power \(K-L\) in the displayed factor is an identity). The desired derivative is their weighted combination. Finally \(P(z,0)=I\), so its entire linear term in \(\epsilon\) vanishes.

## Two colors and the exact cut interpretation

For two colors \(A,B\) with weights \(x,y\), the theorem yields
\[
 P(x,y)-I=(x-y)^2 F(x,y).
\]
At total odd budget two, this says that the three unnormalized **difference operators** are respectively \(D,-2D,D\) for pure \(A\), mixed, and pure \(B\), with the same \(D\). It therefore suffices to test either pure color once. For normalized distributions one must still divide by the three different word counts: the identity is about the unnormalized differences, not their normalized total variation distances.

For several colors, assume the one-branch histogram is balanced for each color. The degree-two difference operator \(Q(z_1,\ldots,z_m)\) is homogeneous quadratic, vanishes when all variables are equal, and has no linear response about any constant schedule. Thus its symmetric coefficient matrix has zero row sums. It admits the exact multicolor form
\[
 Q(z)=\sum_{i<j}D_{ij}(z_i-z_j)^2
\]
with operator-valued weights \(D_{ij}\). The pure test of a union of colors is the cut sum of this quadratic at its indicator. In particular \(D_{ij}\) is half the sum of the two singleton tests minus their union test. These are signed count differences, so the edge weights need not be positive.

This explains why the mixed and complementary tests in the mod-27 census can be inferred, not separately enumerated. At higher total budgets the entire first variation is still absent, but higher-degree terms can encode order; the [single lift swap](collatz_balanced_phase_lifts_second_budget_recovers_memory_20261210.md) already shows that the quadratic term need not vanish.
