# One-apex products at a fixed sum: exact carry centers and free differences

Euler's coupled-bit gap bound fixes just the sum of the two binary halves, leaving their difference adjustable. The complementary low-bit condition is the no-carry part of a more general exact decomposition: for *any* fixed integer sum, the carry string determines the effective center, and only the places where the two bits disagree determine the difference. This gives an explicit finite test for searching nearby centers without freezing both halves.

Let \(U,V\) be \(k\)-bit integers, \(S=U+V\), and write the bits \(u_i,v_i,s_i\) least significant first, \(0\le i<k\). Put
\[
 \phi(U)=\sum_{i=0}^{k-1}u_i2^{-i-1},\qquad f(U)=1-2^{-k}-\phi(U),
\]
so \(f(U)\) is the reversed-complement fraction. Define \(x=U+f(V)\), \(y=V+f(U)\). For a carry string \(c_0,\ldots,c_k\) with \(c_0=0\), \(c_k=\lfloor S/2^k\rfloor\), let
\[
 d_i=s_i+2c_{i+1}-c_i.
\]
The string is feasible iff each \(d_i\) lies in \(\{0,1,2\}\). At \(d_i=0,2\) the two bits are forced equal. At \(d_i=1\) the choice of which bit is 1 is independent of all other such choices.

**The center and free directions are exact:**
\[
 \begin{aligned}
 x+y &= S+2(1-2^{-k})-\phi(S\bmod 2^k)
        -3\sum_{j=1}^{k-1}c_j2^{-j-1}-c_k2^{1-k},\\
 x-y &= \sum_{i:\,d_i=1}\epsilon_i(2^i+2^{-i-1}),
              \qquad \epsilon_i\in\{-1,1\}.
 \end{aligned}
\]
The first identity follows from summing \(u_i+v_i=s_i+2c_{i+1}-c_i\) against \(2^{-i-1}\); the second follows by subtraction, since \(f(V)-f(U)=\phi(U)-\phi(V)\). In particular for a fixed \(S\) the center itself identifies the entire *interior* carry string (the finite binary weights are distinct), without recording any of the independent signs. If the usual leading-bit guards \(u_{k-1}=v_{k-1}=1\) are desired, one simply retains the trajectories with \(d_{k-1}=2\). In the low-bit complement regime \(S\equiv-1\bmod 2^r\), all first \(r\) carry transitions are forced \(0\to0\) and those \(r\) places are all free. Thus each such trajectory contributes \(2^r\) consecutive integer differences in steps of two before the bounded reversed fractional correction, while its center has no free low bits.

An exact two-state program lists the centers with their multiplicities: at bit \(s_i\), transition \(c_i\to c_{i+1}\) is allowed iff \(0\le d_i\le2\), and its multiplicity is 2 for \(d_i=1\), otherwise 1. The difference can be recorded simultaneously by multiplying the transition by the Laurent factor with exponents \(\pm(2^i+2^{-i-1})\) for \(d_i=1\), and by 1 otherwise. Multiply all exponents by \(2^k\) for an ordinary integer-power Laurent polynomial. The remaining dependency is not a hidden arbitrary assignment: once a center is chosen, the adjustable directions are exactly the selected bit places.

## Compare with the actual integer path count

Use the \(2k\)-bit apex word \(b\) formed by the leading word \(U\) followed by the reversed complement of \(V\). Let \(B\) and \(B^\dagger\) be its binary integer and reversed-complement binary integer. Then \(xy=B B^\dagger/2^{2k}\). In the directed one-apex convention with 1 indicating a step from the apex to that spine vertex, the existing weighted inversion formula is \(H=1+\sum_{i<j}b_i(1-b_j)2^{j-i-1}+\#10(b)\). Hence the exact offset from the continuous product is
\[
 H=\frac{(x+y)^2-(x-y)^2}{4}
        +1+\#10(b)-\sum_{i>j} b_i(1-b_j)2^{j-i-1}.
\]
The last sum is nonnegative and \(<k\). This records the comparison that remains to be controlled for exact integer coverage: a center and a signed free difference determine the continuous product, while the local run count and reverse weighted triangle give a finite offset. The decomposition neither improves the \(O(X^{1/3})\) gap by itself nor claims exact coverage.
