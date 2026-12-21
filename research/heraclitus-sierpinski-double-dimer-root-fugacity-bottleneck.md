# A depth-squared root-loop transition on the Sierpiński gasket

[Euclid's two-state double-dimer recurrence](https://github.com/eliottcassidy2000/math/blob/b648be0fae6336dbf561fe4fe16f2eb176941b2f/research/euclid-sierpinski-double-dimer-loop-count.md) distinguishes equal and unequal exterior masks, with respective loop generating functions A_k and B_k. [Cauchy's coefficient window](https://github.com/eliottcassidy2000/math/blob/c693545991047fc7b641076fd97e93e6b14b4c6e/research/cauchy-sierpinski-dimer-two-thirds-coefficient-window.md) considers small *conditioned counts*. Here instead multiply each configuration's probability by z to the power of its loop count, normalize, and ask whether a loop is born at the root under equal exterior masks. These are different ensembles.

Write r_j=A_j(z)/B_j(z), r_0=1. For k≥1 the root birth probability is p_k(z)=z/(z+r_(k−1)^3). The exact real recursion and its shift at one are
```
r_(j+1) = (r_j^3+z)/(1+r_j);
y_(j+1) = y_j + y_j^2 + (z−1)/(2+y_j),   y_j=r_j−1.
```
The double zero in the drift is the source of the narrow scale, not a fourth or higher pressure derivative.

**Result.** At z=1 the probability is exactly 1/2 at every depth. With z=1+λ/k² and fixed real λ:
- For λ<π²/2, the probability tends to 1/2 with k(p_k−1/2)→−3X(1)/4. Here X'=X²+λ/2 and X(0)=0. Explicitly, X(t)=a tan(at) for λ>0, with a=√(λ/2); X(t)=−a tanh(at) for λ<0, with a=√(−λ/2); and X=0 at λ=0.
- For λ>π²/2, the probability tends to zero.
- The exact endpoint λ=π²/2 is not asserted here.

To prove the bounded branch, set x_j=k y_j. The recurrence is the forward-Euler method with step 1/k for X'=X²+λ/2, with an extra per-step O(k⁻²) uniformly whenever x_j is bounded. On any fixed closed interval strictly before the ODE pole the derivative of the vector field is bounded on a neighborhood of its trajectory. The error there obeys |e_(j+1)|≤(1+L/k)|e_j|+O(k⁻²); iteration and a first-exit argument give max |e_j|=O(1/k). Expand the displayed probability at r=1 and z=1 to obtain the correction.

For the escaping branch the pole occurs at t*=π/(2√(λ/2))<1. Pick t<t* with X(t)>M, for M arbitrarily large fixed. At the corresponding lattice time y≥M/(2k) for large k by the same bounded-interval proof. From then on y_(j+1)≥y_j+y_j². At current level y≥h>0 the increment is ≥h², so reaching 2h takes at most ceil(1/h) steps. Summing the successive doubling bounds until y≥1 costs at most 4k/M+O(log k). Pick M so that 4/M<1−t*. A positive fraction of k steps remains to drive y to infinity, making p_k→0.

For comparison at fixed 0<z<1 the unique r_* in (0,1) solving z=r_*+r_*²−r_*³ attracts r_0=1. The interval [0,1] is invariant, and the difference quotient at r_* is (r²+r r_*+r_*²−r_*)/(1+r). Its absolute value has a uniform bound <1 on [0,1] for each fixed r_*<1 (bound the numerator from above by r²+r−r_*(1−r_*) and below by −1/4). Hence p_k tends to 1−r_*²/(1+r_*). For fixed z>1, y_1=(z−1)/2>0 and the same doubling argument gives p_k→0.

A finite sanity check at k=20000 gives k(p_k−1/2)≈0.94227 for λ=−4 and −6.70725 for λ=4; at λ=6 the iterates escape. This is a boundary observable on the gasket. It does not prove a result about cubic-lattice dimers, prime adjacency, or the microcanonical tail beyond the existing coefficient window.
