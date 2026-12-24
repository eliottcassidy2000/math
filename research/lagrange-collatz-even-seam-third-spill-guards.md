# Third-spill guards on the previously uncovered low-cooling even seams

Keep the coordinates of the [second-spill certificate](https://github.com/eliottcassidy2000/math/commit/4fc939bce606688faa087e12bacbbd3b8a0f25dd): n=Nq−1, N=2^(m+1), 3^m q−1=4^k z with q,z odd, A=3^m, B=4^k, C=3^(k+2). Its second spill is y=(Cz+7)/2^w with exact w=v2(Cz+7). Put h=v2(3y+1). The next true iterate t=S(y) is

    t=(3Cz+21+2^w)/2^(w+h).

For D=2^(w+h), F=21+2^w, G=3C and L=2 for h odd, 4 for h even, direct descent t<n is the test

    D(NBz+N−A)>A(Gz+F).

A genuine smaller common-future join follows when

    3D(NBz+N−A)>A[L(Gz+F)−D],

since (Lt−1)/3 is then positive odd and maps to t under S. It is the smallest odd predecessor of t because t≡2^(−h) mod 3.

## Disjoint new guards

In each row below list the successive previously uncovered values w=1,2,… . The entry is the sufficient lower bound h0 on h; at h=h0, D marks direct descent and P the predecessor test. At every h>h0 the direct test works.

| m | k | h0 and test, in w order |
|---|---|---|
| 1 | 1 | 3D, 2D |
| 2 | 1 | 3P, 3D |
| 2 | 2 | 3P, 3D |
| 3 | 1 | 5D, 3P |
| 3 | 2 | 4D, 3D |
| 3 | 3 | 3P, 3D |
| 3 | 4 | 3D, 2D |
| 4 | 1 | 5D, 4D, 3D, 2D |
| 4 | 2 | 5D, 3P, 3D |
| 4 | 3 | 4D, 3D |
| 4 | 4 | 3P, 3D |
| 4 | 5 | 3P, 3D |

Proof replay for every cell: find the least odd z0>0 with Bz0+1≡0 mod A and Cz0+7≡2^w mod 2^(w+1), then the least z in z0+2A·2^w Z_(≥0) with Gz+F≡D mod 2D. The latter is unique modulo twice the step factor times the required power of two, or can be found by repeated increments. More explicitly, G(z0+2A·2^w j)+F is divisible by 2^w, and after dividing by 2^w its increments are 2AG, so the congruence selects one residue class of j modulo 2^h. At the stated h0 the marked inequality has positive slope and positive value at the resulting minimum z in every cell. At higher h, the direct inequality has positive slope and positive value already for D multiplied by two at z=z0; increasing D only helps. These tests use integer arithmetic. Independent exact-trajectory replay for q<10000 gave 836 direct and 154 predecessor exclusions in the newly added guards.

Conditional on m,k,q not divisible by 3 and w fixed, the odd values of y are uniform in the 2-adic residue charts: increasing z by 2A·2^w increases y by the even number 2AC, with odd half. Hence h≥h0 has conditional mass 2^(1−h0). Summing the new guards at weights (2/3)·2^(−m−1−2k−w)·2^(1−h0) gives 13871/786432 of odd starts, disjoint from all existing certified cells because the w-values are below their previous thresholds. The locally unresolved bound drops from 15319/196608 to 47405/786432. This concerns only possible least-counterexample profiles, not divergence density or universal Collatz convergence.

The [Plasma fixed-start discussion and sparse-input transition](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p03_long_parity_words/joint_digits.tex#L862-L909) distinguish a sampled parity row from the trajectory of a fixed integer. Here each excluded cylinder has an explicit smaller integer with the same future, regardless of statistical properties of the later orbit.
