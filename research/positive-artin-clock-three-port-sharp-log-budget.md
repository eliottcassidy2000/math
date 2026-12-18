# The sharp three-port logarithmic budget for a positive clock

The [two-marginal gap budget](https://github.com/eliottcassidy2000/math/blob/0cde797014ea2bb82bda2ce4c2c78d035f30bc01/research/integer-valued-triangle-artin-multiscale-gap-budget.md) charges the two coordinate axes. The sum port gives a third necessary test and improves the coefficient from πN/2 to πN/3. More generally, for d input ports the exact worst-port integrated budget is πN/(d+1). This is an identity for clock capacity, not a sharp constant for band attenuation.

## The third repeated-frequency test

Take any joint probability law on X,Y≥0 with X+Y≤N, and multiplier K(u,v)=E exp(i(uX+vY)). In a cubic comparison the difference coordinates are u=λ₁−λ₃ and v=λ₂−λ₃. If two spectral labels agree, the resulting tests include all three lines (t,0), (0,t), and (t,t): the last is λ₁=λ₂, not an on-diagonal triple unless t=0. These three multipliers have exactly the moduli of the characteristic functions of X, Y and S=N−X−Y, respectively. The reflection on the sum port changes phase only.

For nonnegative compactly supported T write J(T)=∫_{ℝ}−log|E exp(itT)| dt/t². The half-plane Poisson–Jensen inequality gives J(T)≤πE T (see the source above). Consequently J(X)+J(Y)+J(S)≤πN; in particular their minimum is at most πN/3. If intervals I_i=[δ_i,2δ_i] are disjoint and the three lines all have suppression at least b_i throughout each ±I_i, then each J is at least Σ_i b_i/δ_i. Thus

    Σ_i b_i/δ_i ≤ πN/3.

For d ports use X₁,…,X_d and the unused time S=N−ΣX_j. The coordinate rays and all-equal ray in difference space give the same argument with denominator d+1. This requires repeated spectral labels to be included among unwanted tuples. It does not automatically apply to a test that discards those tuples beforehand.

## Exact saturation on a single addition grid

Assume N>0. Choose n independent steps. At each step put a chunk a=N/n on one of the d coordinates or on the slack coordinate, uniformly over d+1 choices. Then every coordinate, including slack, has the law a·Bin(n,q) with q=1/(d+1). In fact J(a·Bin(n,q))=πa n q for q<1/2: write

    log(1−q+q exp(iat))
      = log(1−q) + Σ_{k≥1} (−1)^(k+1)(q/(1−q))^k exp(iakt)/k.

At t=0 this log is zero, so for the negative real part replace each cosine by cosine minus one. Absolute integrability term by term follows from the geometric coefficients and ∫(1−cos(akt)) dt/t²=πak. Summation gives πa q for one step and hence πNq for n. The d=1 endpoint follows from Fatou as q increases to 1/2 and the upper bound (or monotone convergence of the modulus loss). Thus the constant in the integrated worst-port theorem cannot be lowered. If N=0, every charge is zero. As a geometric check, this is the symmetric count of chunk allocations among coordinates of a simplex with a *marked* slack vertex, not independent side allocations.

## The complete feasible region for unequal seam demands

The uniform theorem is one slice of a sharper statement. Name any family of subsets A of the d+1 simplex coordinates (slack included), and request normalized integrated lower budgets b_A on the sums T_A=Σ_{j∈A}T_j. Then all requests can be met simultaneously **if and only if** the following linear system is feasible:

    q_j ≥ 0,  Σ_j q_j = 1,
    b_A ≤ Σ_{j∈A} q_j ≤ 1−b_A  for every named A.

Here b_A is in units πN and N>0. Necessity: choose q_j=E T_j/N. The Poisson bound both for T_A and for its reflection N−T_A (same modulus) gives the two inequalities. Sufficiency: put the entire N on one coordinate j with probability q_j. Then T_A is a Bernoulli chunk with parameter q(A). Its exact charge is πN min(q(A),1−q(A)) by the preceding computation and reflection. Thus a single vertex-supported law simultaneously saturates all reflected mean bounds, even if the requests have no symmetry and share addresses. It can also be convolved in identical smaller chunks without changing any normalized charge. For comparison, [the all-subset endpoint construction](https://github.com/eliottcassidy2000/math/blob/72fcdfc919d33b8339a080596377f067eb6ff414/research/integer-valued-triangle-artin-all-subset-seam-clock.md) prices a subset by the number of runs in a chosen ordering; here the feasibility test has no ordering and allows heterogeneous demands.

Example on four simplex coordinates labelled 1,2,3,4: require the three pair seams {1,2}, {1,3}, {1,4} each to have the full half-budget. The inequalities force q₂=q₃=q₄=1/2−q₁ and hence all four masses to be 1/4. A requested singleton charge even slightly above 1/4 is impossible. If only {1,2} and {1,3} have full half-budget, the feasible means are (a,1/2−a,1/2−a,a) for 0≤a≤1/2, and any one singleton can reach its full half-budget. Thus the third marked seam changes feasibility even though each seam separately has the same individual capacity.

## A multiscale construction using the same coupling

To hit a named range δ≤|v|≤Ω, take M≥max(2,Ω), L=ceil(2πM/δ) (assume 0<δ≤Ω), and put a uniform chunk A∈{0,1/M,…,(L−1)/M} on a uniformly selected coordinate, again allowing slack. Measure the input times; the end of the observation window accounts for any slack. The multiplier in d dimensions is (1+D(u₁)+…+D(u_d))/(d+1), where D(t)=E exp(itA). The sine denominator gives |D(t)|≤1/2 on the named range: for |t|≤Ω, |sin(t/(2M))|≥|t|/(πM). If at least one coordinate of u is in range, the whole step contracts by at most 1−1/[2(d+1)] regardless of the other coordinates. Per-step observation span is only (L−1)/M because chunks are exclusive. Convolve such steps across bands. A specified count K_i has span cost K_i(L_i−1)/M, all ports including their sum stay on the same mesh, and the suppression guaranteed by this construction is at least −K_i log(1−1/[2(d+1)]) in band i. The upper bound and construction give the same scale dependence for fixed d, not matching sharp band constants.

This is a [coherence-versus-cost](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/coherence-vs-cost/README.md) example: the two coordinate tests alone omit the shared seam condition. The elementary repair is not an extra physical read axis, but accounting for what the sum port did not spend. It also refines the [radial band filter](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/radial-band-filter/README.md): one may avoid naming individual frequencies, but not a repeated-label comparison. Nothing here establishes an Artin divisor comparison, automorphic bounds, or global descent.

## Replay

The unit-circle integral below equals J/(πa) for one step by periodizing 1/t², with period 2π/a. The second check samples two-dimensional coupled multipliers, including off-axis frequencies; the proof gives uniform coverage.

```js
for (const d of [2,3,4,8]) {
  const q=1/(d+1), m=32768;
  let sum=0;
  for(let k=0;k<m;k++){
    const t=2*Math.PI*(k+0.5)/m, h=Math.sin(t/2)**2;
    sum+=-Math.log1p(-4*q*(1-q)*h)/(4*h);
  }
  if(Math.abs(sum/m-q)>1e-10)throw Error('normalized sharpness');
}
for(const delta of [1/8,1/4,1/2,1]){
  const M=16,cutoff=2,L=Math.ceil(2*Math.PI*M/delta);
  const D=t=>{
    if(t===0)return [1,0];
    const a=(L-1)*t/(2*M),r=Math.sin(L*t/(2*M))/(L*Math.sin(t/(2*M)));
    return [r*Math.cos(a),r*Math.sin(a)];
  };
  for(let i=0;i<=32;i++)for(let j=-32;j<=32;j++){
    const [a,b]=D(delta+(cutoff-delta)*i/32),[c,e]=D(cutoff*j/32);
    if(Math.hypot(1+a+c,b+e)>2.5+1e-12)throw Error('band attenuation');
  }
}
```
