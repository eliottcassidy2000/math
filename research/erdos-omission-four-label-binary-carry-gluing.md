# Four labels: normalize the overlapping carry digits, not the label law

[Euler's three-label spectrum](https://github.com/eliottcassidy2000/math/blob/25b39253ac9c4ac928363802e7615cb96046ad3d/research/euler-omission-near-worst-dyadic-dimension-spectrum.md) uses the fact that every parent state gives two honest binary digits. At four labels that hypothesis fails, but one boundary carry makes a six-state exact readout. In particular its fractional binary output changes digit with limiting frequency **1/3** (neither 1/4 nor 1/2). The four-label law is singular, and its full Hausdorff dimension is at most H₂(1/3).

## The carry seam

In the [near-worst chart](https://github.com/eliottcassidy2000/math/blob/dce959ad690344cd8fa38aa98f4debb3cbc550d8/research/erdos-omission-near-worst-digit-budget-carry-law.md) the hypersimplex section volumes are in proportion 1:4:1 (by inclusion–exclusion on the cube). Thus S starts at 1 and has transition matrix
```
8 P = [4 4 0; 1 6 1; 0 4 4].
```
Let Y_i=Σ_(j≥1)(S_(i+j)−1)/2^j and C_i=floor(Y_i). The endpoints 0 and 2 have zero probability (they require constant tails). Likewise Y_i=1 requires an all-ones tail apart from events with a tail equal to 0 or 2. So it too is null, and the same argument by localization excludes all dyadic endpoints. The true fractional binary digit at i+1 and the incoming carry obey the exact seam
```
B_(i+1) = (S_(i+1)−1+C_(i+1)) mod 2,
C_i = floor((S_(i+1)−1+C_(i+1))/2).
```
Write w_s(c)=P(C_i=c | S_i=s). Reflection gives w_2=(1/2,1/2), and the first-step seam at state 1 yields w_1=(3/4,1/4), so w_3=(1/4,3/4). Let M_b[(s,c),(t,d)] be 8P_(s,t) if t−1+d=2c+b, and zero otherwise. Every marked binary interval with integer part c and fractional prefix b₁…bₕ has exact mass
```
8^(−h) e_(1,c)^T M_(b₁)⋯M_(bₕ) w.
```
Forgetting the integer part adds the two choices of c. No smoothing or independent error model is involved.

## Exact stationary two-bit law and singularity

The stationary vector of S is (1,4,1)/6. Compute the two successive binary bits from S_1=t,S_2=u,C_2=d; weight each triple by π_t P_(t,u)w_u(d). Their values are (t−1+floor((u−1+d)/2) mod 2, u−1+d mod 2). Summing gives masses (1/3,1/6,1/6,1/3) in the order 00,01,10,11. The output is a measurable shift factor of the stationary ergodic Markov chain. The frequencies therefore converge almost surely, also when conditioning that chain on S_0=1, which has positive stationary probability. Lebesgue measure instead assigns switching frequency 1/2 almost everywhere, proving singularity. At depth h there are just 2 binom(h−1,j) binary prefixes with j internal switches; covering the asymptotic frequency set with prefixes near h/3 proves the dimension upper bound. We do not assert equality or a Markov law for B itself.

For comparison the endpoint interval has an exact elementary formula, for h≥2:
```
P(0≤{Y_0}<2^(−h)) = (3·4^h + 52·6^(h−2))/(4·8^h).
```
Under M_0, the initial (1,0) has only its weight-4 loop. The initial (1,1) enters (2,1) by weight 4, then uses its weight-6 loop and can exit only at the final step to (3,0) by weight 1. The 52 term therefore belongs to the cell with c=1. The actual near-worst endpoint has the exact mass (3/4)·2^(−h). The fractional-part seam at 1 concentrates more strongly than the true cost endpoint at 0.

## Archive connections

- The atlas's marked seam principle says to retain the transition data, not just the marginals. Here the shared bit C is the state that makes composition of the transfer matrices exact.
- The [finite two-color carry machine](https://github.com/eliottcassidy2000/math/commit/efd342) gives the same design principle from another model: normalize an overlap before counting paths, not afterward.
- The [Lucas/K4 historical flip receipt](https://github.com/eliottcassidy2000/math/blob/9a92a3ae3e8550a54968a29caec138ffae43e6e6/research/gilbreath-historical-sign-flip-lucas-receipt.md) distinguishes the reported bit from the auxiliary register. Here B is the reported bit and C is the auxiliary integer carry, not a Rule 90 state.

Scope: the reference recoding model for the rectangular omission host, not a statement for primes or a solution of Erdős #600 or #1033.
