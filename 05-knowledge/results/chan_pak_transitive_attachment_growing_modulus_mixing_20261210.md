# Transitive tournament attachments mix modulo powers of two with growing exponent

2026-12-10. Extends [Gauss's exact mod-four transfer](https://github.com/eliottcassidy2000/math/commit/7ff8de187fecefb9817dbb632716e07335b8be81) and [Parmenides's fixed-power mixing](https://app.slack.com/archives/C0CR5PHT4LR/p1796897673580989). Instead of conditioning on an exponentially rare specified guard pattern, read the entire right guard as binary digits. A triangular elimination then supplies a constant Fourier contraction per \(k+2\) vertices. This is a modular statement for one attachment to a transitive backbone; it does not imply a specific integer path count or an infinite rewired tree.

Let \(H_n\) be the spanning directed path count after attaching one vertex with independent fair orientations to a transitive tournament of order \(n\). Put \(F_n=(H_n-1)/2\). For every \(k\ge1\), its distribution modulo \(2^k\) is at total variation distance at most
\[
             \frac12\,2^{k/2}(2/\pi)^{\lfloor n/(k+2)\rfloor}
\]
from uniform. Thus the odd residue classes of \(H_n\bmod2^{k+1}\) are asymptotically equidistributed even for \(k\) growing. For example take \(k\le(1-\epsilon)\sqrt{2\log_2(\pi/2)\,n}\) with fixed \(\epsilon>0\); throughout the genuinely growing portion of this range the error tends to zero, and the displayed formula also gives exponential decay at fixed \(k\).

## Uniform pivot increments

For old vertices ordered from winner to loser, the [even-path cut formula](https://github.com/eliottcassidy2000/math/commit/61bf3da9fa9a2027c2aac842e1768f36a9000ae4) gives, with independent fair bits \(x_i\),
\[
   F_n=\sum_{i<j} a_{j-i} x_i(1-x_j),
   \qquad a_1=a_2=1,\quad a_d=2^{d-2}\quad(d\ge2).
\]
Indeed a directed even-order path from \(i\) to \(j\) chooses an even number of the intervening vertices, and the complementary transitive tournament has one spanning path. The bit convention is that \(x_i=1\) when the new vertex beats \(i\).

Modulo \(2^k\), distances beyond \(k+1\) drop out. Cut the vertices into consecutive full blocks of length \(k+2\), with any trailing vertices left unmarked. In each full block use its first vertex as a pivot. Distinct pivots do not interact modulo \(2^k\), so conditional on all nonpivot bits, \(F_n\) is affine in the independent fair pivots. The increment \(D_i\) at pivot \(i\) is
\[
  D_i=\sum_{j>i} a_{j-i}(1-x_j)-\sum_{j<i} a_{i-j}x_j
             \pmod {2^k}.
\]
Given all bits outside its own right guard \(\{i+1,\ldots,i+k+1\}\), this increment is exactly uniform modulo \(2^k\): use the bits at distances \(1,3,4,\ldots,k+1\), whose weights are \(1,2,4,\ldots,2^{k-1}\); the distance-2 bit is merely an independent shift. The statement includes \(k=1\), using just distance 1.

## Eliminate guards from right to left

For a nonprincipal frequency \(t\bmod 2^k\), conditional expectation over the pivots gives Fourier magnitude bounded by the product over pivots of
\[
       g_t(D_i)=\left|\frac{1+e^{2\pi \mathrm i tD_i/2^k}}2\right|.
\]
The guards do affect neighboring increments, so unconditional independence of the \(D_i\)'s is not assumed. Instead integrate the last right guard first. That guard can affect its own increment and the next pivot's increment, but no earlier one; at the last pivot the next factor is absent. The average of its own factor is a constant, independent of all remaining bits, by exact uniformity. Repeat moving left. Thus the Fourier coefficient is bounded by the constant raised to the number of full blocks.

If the character has order \(M=2^j\ge2\), that constant is \(M^{-1}\sum_{u=0}^{M-1}|\cos(\pi u/M)|=M^{-1}\cot(\pi/(2M))\le2/\pi\). The finite cosine sum follows by pairing opposite angles and summing a geometric series; the inequality is \(\tan x\ge x\). Finally Cauchy–Schwarz and Parseval bound total variation by half the square root of the sum of squared nonprincipal Fourier magnitudes, giving the claim. This mechanism spends no rare good-guard event and needs no transfer-matrix diagonalization.
