# All residue classes of the Collatz fresh-join leading coefficient

Continuation of the [four-mark tariff theorem](https://github.com/eliottcassidy2000/math/commit/037572256010ca52de613969235a0eb5049f2408), itself extending Weil's fresh pair graph. The polynomial degree is already known exactly: D=floor((K−2)/4) for K≥4. This note computes its leading coefficient for **every** K and, more generally, counts nearly extremal marked cores at arbitrary fixed resource excess.

Let L=D+1≥2, m=D−1≥0, K=4D+2+h with h∈{0,1,2,3}; the leading coefficient of the eventual fresh-count polynomial is A_(m,h)/D!. Define P_h by A_(m,h)=2·4^m P_h(m). With binomial polynomials at all integer arguments,
```
P0=1
P1=6 +(17/4)m
P2=69/2 +(175/4)m +(289/16) binom(m,2)
P3=4191/8 +(2383/4)(m−1) +(21777/64) binom(m−1,2)
   +(4913/64) binom(m−1,3) − (5/8) 1[m=0].
```
K=4 and 5 have constants 1 and 8. The rest of the result is exact for all D; in particular the first complete blocks of leading numerators are (2,12,69,382), (8,82,626,4191), (32,464,4482,35828), (128,2400,28152,263122), (512,11776,162752,1745248).

## Resource excess is nonnegative and local

Keep only paths with exactly L positive waiting sites after the first asymmetric reverse edge. Write g_i for their absolute index gaps, P(g)=g mod2, and B0,Bf for first and last path costs. The previous theorem gives each seam cost B_i≥8+P(g_{i+1})−P(g_i). Split the total excess above 8L−4 into half-unit local charges:
```
t0=(B0−P(g1)−2)/2,
ti=(Bi−8−P(g_(i+1))+P(g_i))/2,
tf=(Bf+P(gL)−2)/2.
```
All are nonnegative integers (even numerators by parity). Their sum is h=K−(4L−2). This is true for every h≥0, not just maximal-loop paths. A bounded total h limits initial cost to 3+2h, final cost to 2+2h, and any middle cost to 9+2h. By the two-adic last-mark cutoff, every middle starting gap is at most 7+2h; a gap at an exit is at most 2+2h. Thus a finite gap transfer is exact, independent of L. We retain orientation implicitly by choosing the initial positive gap and then counting both terminal carry signs; replacing the two words swaps initial orientation and terminal sign, so each unordered pair counts exactly once.

Construct vector I(x), matrix M(x), and column E(x) with entries counting loop-erased cores, setting x^(local charge) and working modulo x^(h+1). I emits the first zero from the initial state with its first edge asymmetric; M moves between successive zeros with no interior zero; E ends at equal indices and nonzero carry, allowing all nonzero idle steps that still satisfy integrality. Every path is finite by monotone mark counts and contraction of nonzero idle carries. Then the exact number of loop-erased cores with L zeros and budget 4L−2+h is
```
[x^h] I(x) M(x)^(L−1) E(x).
```
At h=0, I0=e1^T, E0=e2. Matrix M0=2uv^T where u=e1+e2 and v=e1+e2+e3, so M0²=4M0. The first-order 3×3 block M1 is
```
4  6  4
10 12 10
1  1  1
```
and v^T M1 u=34, equivalently the rank-one projector Q=M0/4 obeys Q M1 Q=17Q. This is an exact finite seam census with largest cost 15 for all four optimal residue classes; the code computes the actual transition polynomials without preassigning these blocks.

## Why finite replay proves all m

Modulo x^(h+1), (M²−4M)^(h+1)=0 since M0²=4M0. Thus for fixed h the coefficient sequence in m obeys the recurrence T^(h+1)(T−4)^(h+1), T the forward shift. It consists of 4^m times a polynomial of degree at most h, with at most h+1 initial exceptional terms. In particular all four claimed sequences satisfy the common order-eight recurrence T^4(T−4)^4. Checking the first eight m values proves the displayed formulas exactly; the replay also checks three extra. The independent full carry graph gave the first three four-entry blocks through K17.

**General slack theorem.** For every fixed h≥0 the normalized coefficient A_(m,h)/(2·4^m) is eventually a polynomial of degree exactly h with leading coefficient (17/4)^h/h!. Indeed for h positive the top-degree contribution comes from choosing h separate middle transitions with x-degree one, separated by nonempty trains of M0, and no excess on I or E. Each insertion gives Q M1 Q=17Q and costs one factor of 4. The count of such choices is m^h/h!+O(m^(h−1)). Any adjacent pair of costly transitions, higher-degree transition, boundary-position effect, or nonzero charge on I or E has at most h−1 free position choices. All entries are nonnegative; no leading-term cancellation. This yields an exact asymptotic regime for arbitrary near-minimal resource slack, including h≥4 where the selected L need not be the maximal number of waits for that K. The code truncates at h=3 for the explicit polynomial formulas only. The general proof uses the bounded charge, rank-one projector, and finite first-order seam census.

Three separate archival directions:
* [July multiscale witness composition](https://github.com/eliottcassidy2000/math/commit/90b87e55c59828a3cc8735fe110d2cca205377f2): separated marked refinements can be inserted at arbitrary independent scales. Here separated first-order costly seams project back to a one-dimensional lane, producing the binomial leading term. The original lonely-runner band condition and the present carry charge are different invariants.
* [May Lucas/Wythoff summand graph](https://github.com/eliottcassidy2000/math/commit/e992a76d60dac6308eecc55ff4983922f50751b4): a finite exceptional module feeds a persistent generating spine. Here the extra transient at h=3,m=0 is explicit; the rank-one spine determines all eventual coefficients.
* [July Hamming-two common-scale rigidity](https://github.com/eliottcassidy2000/math/commit/98a10462ae5f95cc886f841fe9f92a84c342a3c0): named splice capacity, not average coverage, is what permits a height-independent reduction. The local gap cutoff gives the exact finite transfer rather than an asymptotic guess.

[Exact reproducible replay](https://github.com/eliottcassidy2000/math/blob/ac359574f59e7e567cd648f74bd505d5431090a1/research/code/hadamard_collatz_near_minimum_fresh_seam_polynomials.js). This does not bound the extra-halving budget of arbitrary actual Collatz seeds. It counts word-pair cores at equal total valuation with actual integral gluing, not convergence of all positive orbits.
