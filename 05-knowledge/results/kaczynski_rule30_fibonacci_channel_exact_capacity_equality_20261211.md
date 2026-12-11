# Exact equality and stability in the Fibonacci clock-channel capacity

Take [Hadamard's lag-two channel and its canonical decoder](hadamard_rule30_lag_two_zero_error_fibonacci_capacity_20261211.md).
For an arbitrary allowed input distribution let \(V\) be
the right word, \(U\) the left observation, and \(V_c(U)\)
the canonical word (starts at one, never has adjacent zeros).
Let \(z(V)\) count zeros in the first \(w-1\) bits.
Let \(M\) be the number of canonical cells available under the
prescribed zero budget, or \(F_{w+1}\) without a budget,
and let \(Q\) be their uniform-cell, uniform-within-cell
output law. With all information measured in bits,
\[
 \log_2 M-I(V;U)=
 D_2(\mathcal L(U)\Vert Q)
 +\mathbb E[z(V)-z(V_c(U))].
\]
This is an identity: on a compatible input/output pair the
likelihood ratio against \(Q\) is exactly
\(M2^{-(z(V)-z(V_c(U)))}\), and conditional divergence
averages to mutual information plus the output divergence.

Call a zero defective if it lies in the first \(w-1\) bits
and is either at the first bit or is preceded by another
zero; write \(d(V)\) for their number. Then
\[
       \mathbb E[z(V)-z(V_c(U))\mid V]\ge d(V)/2 .
\]
Indeed use the original injective charge of canonical drops
to zeros of \(V\). A defective zero at position \(i\) cannot
be charged from a drop at \(i-1\) by a preceding original 1.
It can only be charged via \(U_i=1\) at its own free
position. Conditional on \(V\) that bit is fair. Thus each
defective zero is uncharged with probability at least a half,
and the gap counts all uncharged zeros.

Consequently every capacity-achieving distribution has exactly
the following form:
1. It assigns mass only to words with \(d(V)=0\), i.e. a
   prefix of length \(w-1\) that starts at one and has no
   adjacent zeros (for the empty prefix the condition is
   vacuous).
2. When grouped by their canonical channel row, these words
   give each available canonical cell mass \(1/M\).

For the converse in this classification, a word satisfying
the prefix condition is already canonical except possibly
at its last bit. When its penultimate bit is zero the last
bit of the right word is never used to impose a constraint;
switch it to one if necessary. So the noncanonical members
of these equivalence classes are **literal duplicate rows**,
not new saturated faces. If the penultimate bit is one
there is no duplicate. Uniform mass across canonical classes
then gives equality in both parts of the identity.

In particular a distribution within \(\delta\) bits of
capacity puts at most \(2\delta\) mass on genuinely defective
inputs. Its output law is within
\(\sqrt{\delta\log 2/2}\) in total variation of \(Q\)
by Pinsker. The law of the canonical decoded class is at
least as close to uniform, by data processing.
Thus the Fibonacci code is rigid at the level of channel
rows, even though other banks can realize arbitrary
overlapping bipartite support patterns.
