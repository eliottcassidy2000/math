# Rule 118 has an exact universal right half and a sharp one-site obstruction

[Fermat's impulse seam](https://github.com/eliottcassidy2000/math/blob/7a1c8bd427980ac31a49c6418286a76a755501bc/research/fermat-rule118-single-impulse-stationary-seam.md) gives the whole single-impulse solution. Its right wave in fact survives every change to the left of the rightmost seed. But the first site outside it can differ at **every time**, even on a two-pulse finite seed.

Let R be the rightmost initial 1, with all higher sites initially zero. Put Y_j(t)=u_t(R+t−j) and B(j)=1 for j≥0 with j≢2 mod 3, zero otherwise. For every such initial tape,
```
Y_j(t)=B(j) for j≤t. In physical coordinates, u_t(x)=B(t+R−x) for x≥R.
```
Indeed the moving update is Y_j(t+1)=f(Y_j(t),Y_(j−1)(t),Y_(j−2)(t)), with all negative lanes zero and lane zero always one. The Rule 118 truth table is
```
f(a,0,0)=a;   f(a,0,1)=1;   f(a,1,0)=1;   f(a,1,1)=0.
```
At j≥1 the two clean predecessors of B never form 00, so they set the lane regardless of its old value. The exact deadline follows by advancing one site per step. Furthermore, these are all eight truth-table entries: among elementary rules, demanding this particular 110 right wave by the same *old-bit-independent local reset* design, with a quiet zero background and a persistent leading 1, forces Rule 118 uniquely.

**One missing site is real.** Initial ones at −2 and 0, and nowhere else, give this exact solution, with W from [Fermat's left wave](https://github.com/eliottcassidy2000/math/blob/aa8ef4b191dc425631d6c6661d2ce3c5899f6ccd/research/fermat-rule118-all-width-four-cycle-and-left-wedge.md):
```
u_t(x)=W_(t+x+2)(t+2) for x≤−2;
u_t(−1)=1[t≡1 mod 3];
u_t(x)=B(t−x) for x≥0.
```
All stencils except those centered at −2,−1,0 are internal to one of the two known waves. On sites −3,−2,−1,0,1 the seam words are 01010 at t=0, 11111 at t=1, then 00001,10010,11111 periodically from t=2. The three stencil checks give respectively 111, 000, 001, 011, 000 when using the five words for t=0,…,4. After t=4 the seam words and checks repeat with period three by the left-wave recurrence. At t=0 the proposed row is exactly the two-pulse seed. Thus u_t(−1)=1−B(t+1) for every t≥0, proving the deadline j is optimal at every j≥1 (use t=j−1 with this seed). On the single impulse the same site's eventual clock is B(t+1), so the same right half conceals a permanent phase difference.

**What the missing read does.** With R=0, let b_k=u_(3k)(−1). The right input at −1 cycles 110. The two 1's flip b twice and the closing zero applies OR with the left input. Hence b_(k+1)=b_k OR u_(3k+2)(−2). One sampled adjacent signal is the relevant register; the right density 2/3 never reads it. The b-clock has at most one change.

**Rule 30 is structurally different.** In the same right-front coordinates its gate is a XOR (b OR c); the own-lane variable a is always permutive. Editing just lane j≥1 at time zero while holding all smaller lanes fixed changes that lane at every subsequent time. This proves that a Rule-118-style finite reset certificate for right-rim lanes cannot carry over. It says nothing about eventual periodicity or balance of the *stationary* Rule 30 center.
