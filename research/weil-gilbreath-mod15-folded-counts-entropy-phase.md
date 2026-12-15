# Four folded mod-15 counts: exact tariff and an entropy phase boundary

[Euclid's sharp binary ±7 veto](https://github.com/eliottcassidy2000/each-problem/blob/0b26dc80c4012959244aa69635ae96fd5c76623f/gilbreath/three-loss-sharp-mod15-two-class-veto.md) optimizes separation for one yes/no mark. Inspired by [the Poisson pilot alphabet result](https://github.com/eliottcassidy2000/math/blob/ba7d78118c19c54bdb10aaa538cae54727021adc/research/pilot-poisson-all-alphabets-factorial-quantization-gap.md), here the question is which *classes* to keep separate if the null is uniform and the alternatives are route-compatible histograms. The transfer is exact only at the level of choosing an observer. The distributions and objective are different.

## Four counts give the exact folded relaxation

Use u=p/4 modulo 15 and groups A=±1, B=±2, C=±4, D=±7 in u, corresponding respectively to actual prime residues ±4, ±7, ±1, ±2. Write a,b,c,d for the four measured proportions. The minimum stationary transport tariff among full histograms consistent with these folded proportions is exactly

    1/2 + (15/2) max(0, a+b−d, d−a).

Indeed the [least half-arc formula](https://github.com/eliottcassidy2000/math/blob/7d1a0134867c99ce66898b5cc23e6b01dd46f2d8/research/petersen-divisor-nested-seams-and-gilbreath-half-wheel.md#3-resume-the-wheel-exact-nonuniform-half-arc-tariff) is convex and invariant under reflecting the residue cycle. Average the histogram with its reflection: the groups are unchanged and the tariff cannot increase. For the symmetric histogram use per-class masses A=a/2, B=b/2, C=c/2, D=d/2. Checking the fifteen length-eight arcs, their minimum is the minimum of 1/2, C+2D and 2A+B+C. All remaining arcs dominate one of these via nonnegativity. All three candidates occur. Thus the average is optimal among compatible histograms and supplies the displayed formula. This does not assume actual primes are symmetric.

There are finite open-walk versions with named endpoints and no closure loss. In increasing unit order (1,2,4,7,8,11,13,14), take potentials

    F_1 = (−6,−8,−12,−18,−20,−11,0,−2)
    F_2 = (−18,−5,−9,0,−2,−8,−12,−14).

For q(u,v)=[u+8−v]_15 and weights s_1=(1,1,0,−1), s_2=(−1,0,0,1) on the four groups, all 64 pairs obey 2q−1−15 s_i(u)≥F_i(v)−F_i(u). Nonminimal actual quotients only increase the left hand side. Thus with N starting labels, total quotient Q, integer group counts n_A,…,n_D, and fixed initial/terminal u,v, the necessary inequalities are

    15(n_A+n_B−n_D) ≤ 2Q−N + F_1(u)−F_1(v)
    15(n_D−n_A)     ≤ 2Q−N + F_2(u)−F_2(v).

The endpoint-free errors are 20 and 18 respectively. These are separate from the stronger specialized ±7 endpoint error and complement it when the other counts are reported. The potentials themselves verify the finite inequalities without any analytic prime counting.

## Exact information projection and minimal number of symbols

Let gamma be a mean-cost cap between 1/2 and 19/8. Put delta=(gamma−1/2)/15, and let U be uniform on the eight units. Among all stationary histograms satisfying the cap, the unique minimizer H* of KL divergence from U is reflection symmetric by strict convexity, with per-class masses A,B,C,D as follows. The two active candidates for the constraint are A+B−D≤delta and D−A≤delta.

* For 0<delta≤delta_0=1/(2(7+sqrt(6))), put B=2delta, D=A+delta, C=1/2−3delta−2A. There is a unique positive A satisfying C=sqrt(A(A+delta)).
* For delta_0≤delta<1/8, put (A,B,C,D)=x(1,1,y,y²) with x=1/(2(2+y+y²)) and y∈(1,sqrt(3/2)] chosen by delta=x(2−y²). At delta=1/8 the reference itself is feasible.

For the first branch, with linear forms C+2D and 2A+B+C, the log-mass gradient (up to a common constant) is a linear combination of those forms with nonnegative multipliers log(C/B) and log(A/B). Both constraints are tight. To see nonnegativity, A≥2delta holds exactly when delta≤delta_0 by substituting 2delta into the increasing function 2A+sqrt(A(A+delta)); then C≥A≥B. For the second branch only the C+2D constraint has a nonzero multiplier, log y. The other inequality holds exactly when y²≤3/2. Thus these positive distributions are feasible and satisfy the sufficient convex first-order criterion. The two formulas match at delta_0. The actual mean-cost transition is 1/2+15 delta_0≈1.29369365.

At the reference cap gamma=3/4, the least-favorable masses in A,B,C,D are approximately (0.14729664,0.03333333,0.15540671,0.16396331). The minimal divergence is 0.11688594 nats per label. The binary ±7 mark has minimum divergence 0.11599286: its feasible maximum proportion is 1/15, while its uniform reference is 1/4. The binary mark is therefore quite close but not exact for this objective. This computes the divergence for that mark, not the optimality of that mark for binary divergence among all subsets.

The full minimum divergence can be retained by grouping exactly the equal likelihood ratios H*(i)/U(i). It cannot be retained by any coarsening that merges two different ratios: evaluating that coarsening at H* already makes the divergence strictly smaller by the categorical chain rule. Conversely for a ratio-preserving grouping, the log-ratio is constant on each cell. The grouped divergence for any feasible H is the grouped divergence from grouped H* plus the expectation of that log-ratio. The latter is at least its expectation under H*, by the first-order criterion, which proves equality of the minimized values. Therefore the minimum alphabet size is exactly **four** below the transition, **three** from the transition to the uniform endpoint, and one at the uniform endpoint. In particular four suffice at the working cap and every three-symbol mark loses something. This is a likelihood-ratio grouping, not the Poisson singleton-tail rule.

As an illustrative interpretation only, for iid uniform residue samples the method of types gives that minimum as the exponential rate of the stationary admissibility event (or, after a grouping, of its projected event). Upper bounds use at most (N+1)^8 types; the matching exponential lower bound for an interior cap follows by approximating a minimizer from the strict feasible side and then by rational types. For the grouped model use cells of its uniform image. Actual consecutive primes are **not** iid. The two open-walk inequalities above are deterministic necessary tests on their measured counts for the specified odd three-loss route. No probability that actual primes satisfy them, no unconditional exclusion, and no Gilbreath or uniform run result is claimed.

## Replay of the deterministic tests

```js
const U=[1,2,4,7,8,11,13,14],g=[0,1,2,3,3,2,1,0];
const F=[[-6,-8,-12,-18,-20,-11,0,-2],[-18,-5,-9,0,-2,-8,-12,-14]];
const S=[[1,1,0,-1],[-1,0,0,1]], counts=[];
for(let a=0;a<15;a++){
 const h=[0,0,0,0];
 for(let i=0;i<8;i++)if((U[i]-a+15)%15<8)h[g[i]]++;
 counts.push(h);
}
const cand=["1,1,1,1","0,0,1,2","2,1,1,0"];
if(!cand.every(x=>counts.some(h=>String(h)===x)))throw Error("arc");
if(counts.some(h=>!cand.some(s=>s.split(",").every((x,i)=>+x<=h[i]))))throw Error("dominance");
for(let b=0;b<2;b++)for(let i=0;i<8;i++)for(let j=0;j<8;j++){
 const q=(U[i]+8-U[j]+15)%15;
 if(2*q-1-15*S[b][g[i]]<F[b][j]-F[b][i])throw Error("potential");
}
```

This adds a folded count comparison to the [same-window interval certificates](https://github.com/eliottcassidy2000/math/blob/9adaa6b7600b5e8833e26b2fba81ca56e2eeade7/research/weil-gilbreath-overlapping-arc-reports-exact-tariff.md) and remains separate from [ordered transition slack](https://github.com/eliottcassidy2000/math/blob/47de8918ce01a8b6621b11f5b45685356ef45d15/research/gilbreath-mod15-quantized-transition-slack-and-frontier.md) and from the marked full-conductor tests.
