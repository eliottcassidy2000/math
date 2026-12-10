# Unequal perturbations switch off the two-cube record bonus

For fixed integers a,b,d with abd(b−d)≠0, consider the local representation density of

    x₁³ + x₂³ + (a w₁³+b w₁) + (a w₂³+d w₂) = N.

For p≥5 not dividing abd(b−d), uniformly in N, it is

    1 + (2/p)·1_[N≡0 mod p and b²+bd+d²≡0 mod p] + O(p^(-3/2)).

In particular the good-prime singular series is bounded above and, after excluding a fixed finite bank, bounded away from zero. This contrasts with the split-prime bonus for **identical** slopes in the [two-perturbed-slot observation](https://app.slack.com/archives/C0CR5PHT4LR/p1796902376082429). There, b−d=0 and the argument below is inapplicable at every prime. Here the first-order bonus survives only at the finite slope-ratio resonances where d/b is a primitive cube root in F_p. The count does not prove that any specific integer is represented by positive variables.

## Pair both sorts of variables

Use sum/difference coordinates (s,u) for the pure cubes and (t,v) for the other two slots. Multiplying the equation by four gives

    s³ + 3s u² + a t³ + 3at v² + 2(b+d)t + 2(b−d)v = 4N.

At t=0 the coefficient of v is a unit, so there are exactly p² choices, irrespective of s,u and N. This replaces the exceptional axis of the equal-slope problem by an ordinary linear solve.

For t≠0 complete the square in v and write

    R(t) = −a t⁴−2(b+d)t²+4Nt+(b−d)²/(3a).
    3s u²+3at v'² = R(t)/t − s³.

For s,t both nonzero, the count of binary quadratic solutions is

    p − χ(−a st) + p χ(−a st)·1_[s³=R(t)/t].

This is the standard split/nonsplit binary-quadratic count (at zero right-hand side use p+(p−1)χ(−a st)). On the t≠0, s=0 axis, the count is p times 1+χ(3aR(t)), since u is free. The baseline terms from the three regions sum to p(p−1)²+p²+p(p−1)=p³, and the interior sum of −χ(−a st) vanishes. Thus the **exact affine count** is

    C_p(N) = p³
       + p Σ_(t≠0) χ(3aR(t))
       + p Σ_(s,t≠0; s³=R(t)/t) χ(−a st).

## The common square test controls both excess terms

The quartic R is a constant times a square over the algebraic closure exactly when N=0 and b²+bd+d²=0 in F_p. The missing cubic coefficient forces the quadratic square root to have zero linear coefficient, the linear term of R then forces N=0, and equating the remaining coefficients gives the stated slope relation. If R is not a square in this sense, its quadratic character sum is O(√p).

For the torus term, the normalized curve s³=R(t)/t is geometrically integral: R(t)/t has a simple pole at t=0 since b−d is a unit. The function st is not a square on this curve if R is not a square. Indeed choose a nonzero root of R of odd multiplicity m over the algebraic closure. At a point above it the Kummer parametrization gives order m/gcd(3,m) for s, which is odd, while t is a unit. One may see this by writing the right side locally as z^m times a unit with a cube root in the completed ring and normalizing s³=z^m. The quadratic cover by sqrt(−a st) is therefore geometrically integral. Apply the Hasse–Weil bound to the curve and the double cover: both have bounded genus (the branch divisors lie over the fixed-degree root, zero and infinity sets), and the removed boundary has O(1) points. The difference of their torus counts is the weighted sum above and is O(√p). Thus neither correction produces a first-order term. For background on the curve estimate, see [these notes on Weil bounds](https://achinger.impan.pl/ag2026/notes-apr21.pdf#page=117).

In the resonant case R(t)=−a(t²+(b+d)/a)² and p is split for the primitive cube roots, hence χ(−3)=1. On the s=0 axis χ(3aR)=1 except at at most two roots, so the axis term is p²+O(p). On the torus, (st)³=−a[t(t²+(b+d)/a)]² implies χ(−a st)=1 at every torus point, and the same geometrically integral cubic curve has p+O(√p) torus points. This is the second p² correction. In particular the two axes are not two independent slope tests: the same square condition controls an axis and a joint curve.

## Higher conductor is too small to affect the bonus

For a primitive additive frequency mod p^j the two pure-cube sums satisfy S_2=p and S_j=p² S_(j−3) for j≥3 (with S_0=1). Summation over the last digit forces the input divisible by p for j≥2; after writing the input as p times another variable, the phase loses three digits, giving the recursion for j≥3. The prime-field pure-cube bound and the recursion give |S_j|≪p^(2j/3). The two perturbed cubics have only simple stationary roots, if any, mod p, since the linear and cubic coefficients are units. Last-digit summation followed by the quadratic middle-digit Gauss sum gives magnitudes ≤2p^(j/2); for j=2 this is the direct stationary count. In the normalized fourfold Fourier coefficient, summing over primitive frequencies costs p^j. Thus j=2 contributes O(p^(-2)), and j≥3 contributes O(p^(-2j/3)). The total is O(p^(-2)). This establishes the stated first-order formula and the convergent good-prime tail.

## Exact affine replay

The replay compares direct cyclic convolution against the paired-curve identity on resonant and nonresonant targets. It does not use the asymptotic bound as a test oracle.

~~~js
for(const [p,a,b,d,N,want] of [
  [7,1,1,2,0,413],[13,1,1,3,0,2405],[19,1,1,2,0,6745],
  [7,1,1,2,1,308],[31,1,1,2,0,29233],[19,2,1,3,4,7163]
]){
  const mod=x=>(x%p+p)%p, F=Array.from({length:p},(_,i)=>i);
  const inv=x=>F.find(i=>mod(i*x)===1);
  const sq=new Set(F.map(x=>mod(x*x)));
  const chi=x=>(mod(x)===0?0:sq.has(mod(x))?1:-1);
  const R=t=>mod(-a*t**4-2*(b+d)*t*t+4*N*t+(b-d)**2*inv(3*a));
  let axis=0,inside=0;
  for(let t=1;t<p;t++){
    axis+=chi(3*a*R(t));
    for(let s=1;s<p;s++)if(mod(s**3*t)===R(t))inside+=chi(-a*s*t);
  }
  let h=Array(p).fill(0);h[0]=1;
  for(const f of [x=>x**3,x=>x**3,x=>a*x**3+b*x,x=>a*x**3+d*x]){
    const v=Array(p).fill(0);for(const x of F)v[mod(f(x))]++;
    h=h.map((_,i)=>h.reduce((z,x,j)=>z+x*v[mod(i-j)],0));
  }
  if(h[N]!==want || h[N]!==p**3+p*(axis+inside))throw Error([p,a,b,d,N]);
}
~~~

## Three archive connections with concrete roles

- [Pythagorean conic graphs](pythagorean_form_conic_graphs_rp_margin_20261018.md): count the generic nondegenerate conic, then subtract the axis where the same coordinates cease to represent it. Here that axis is exactly linear once the slopes differ.
- [Paley’s first geometric resistance](paley_least_resistance_runs_one_modular_form_20261014.md): distinguishing a reducible contribution from a genuine curve factor is more useful than fitting its values. Here the test is whether R is a square before treating the torus twist as an independent curve.
- [The path-count ray compiler](sequence_gf_20261110/rays/PROOF.md): isolate a finite seed bank before applying a repeating rule. The pure-cube conductor term starts with S_2=p, then repeats in three-digit steps; applying a square-root bound to every pure conductor would miss that distinction.
