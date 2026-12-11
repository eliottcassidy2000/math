# The square-root threshold for clean odd tournament traces is π

**PROVED, sharply to first order.** Let n tend through orders admitting a doubly regular tournament, and let ℓ=2m+1 vary. For each fixed ε>0, at ℓ≤(π−ε)√n the doubly regular tournament is the strict clean trace extremizer for all sufficiently large n: a minimum if m is odd and a maximum if m is even (m≥2). Conversely whenever ℓ/√n→λ with π<λ<2π, the doubly regular tournament is eventually **neither** extremum. The same counterexample argument works in any higher open band with sin λ<0. This sharpens the [previous square-root range](https://github.com/eliottcassidy2000/math/commit/23815e84542e6d632cd81af6148702737b8372fe). These are unthinned closed-walk traces, not simple cycles. The exact π window is bounded below using the actual triangle-flipped competitor.

## The supporting tangent below π

For a regular board let D=A−Aᵀ. Off the constant line A=(-I+D)/2. Let x_i be the n−1 eigenvalues of −D² there, of mean n. A doubly regular board has all x_i=n. For sign-normalized trace differences the function is

    f_m(x)=(-1)^(m+1) Re[(-1+i√x)^(2m+1)]
          =(1+x)^s sin θ(x),
    s=m+1/2,    θ(x)=(2m+1) arctan(1/√x).

The spectrum comparison asks whether Σ f_m(x_i)≥(n−1)f_m(n). The earlier monomial tangent proof already covers n≥4m²; for the rest it suffices to consider m→∞ and n/m² in a fixed interval [c₁,4] with c₁>4/π². Choose c₀ strictly between 4/π² and c₁.

On x≥c₀m², θ is positive and bounded away from π, so sin θ≥c θ with c>0 independent of x and m. For H=(1+x)^s, direct differentiation gives

    f_m″/H = [s(s−1)/(1+x)²−θ′²] sin θ
             + [2s θ′/(1+x)+θ″] cos θ,
    θ′=−s/[√x(1+x)].

In this range θ≥s/√x, and |θ″|≤2s/[√x(1+x)²] for x≥1. The negative terms in the displayed second derivative are negligible compared with s(s−1)sin θ/(1+x)²: θ′² loses O(1/x), and the entire cosine bracket loses O(1/s). Thus f_m is strictly convex on [c₀m²,∞) for all sufficiently large m. Its tangent at n supports it there.

For x<c₀m² the tangent is already negative and far below the function. In fact θ(n) stays in a compact subinterval of (0,π), and f_m′(n)/f_m(n)=s/(1+n)+θ′(n)cot θ(n)≥(s−O(1))/(1+n). Since n−x is a fixed positive fraction of n, the tangent is ≤−f_m(n) once m is large. On the other hand |f_m(x)|≤(1+c₀m²)^s=o(f_m(n)), uniformly on the low range. This proves strict support everywhere except x=n. Sum the supports, cancel the linear part by the fixed mean, and restore the sign (-1)^(m+1). No assertion about regular graphs with non-tournament skew entries enters the argument.

## The two sides above π

For the [single directed-triangle flip](https://github.com/eliottcassidy2000/math/commit/abb778af7cfd05e324b94baf71152a16d028c8f3), the only changed x_i are n±√(12(n−3)), each twice. Set H_n=(1+n)^s. If ℓ/√n→λ>0, then the two ratios H(n±√(12(n−3)))/H_n tend to e^(±√3 λ), and both phases tend to λ. Consequently the sign-normalized trace difference *before* the common 2^−ℓ factor, divided by H_n, tends to

    4 sin λ [cosh(√3 λ)−1].

It is strictly negative when sin λ<0. In contrast, the regular carousel has an x_i pair at cot²(π/(2n)) and all other x_i at most cot²(3π/(2n)). For the largest value, θ is of order n^−1/2 and positive, giving a positive main term of order n^−1/2(1+x_max)^s. All other evaluations together are exponentially smaller relative to that term, since the squared-magnitude ratio is asymptotically 1/9 and m is of order √n. The doubly regular baseline (n−1)f_m(n) is also negligible. Thus the carousel has strictly positive normalized difference. Restoring the trace sign cannot remove the straddling. Paley prime orders give unbounded admissible n, and choosing the nearest odd ℓ realizes any stated λ.

## The actual triangle flip crosses at a constant offset

Write a=ℓ−π√n and b=π√3. Uniformly for a bounded, the exact spectrum gives a sharper comparison:

    √n · (normalized triangle difference before 2^−ℓ) / H_n
       = 4[b sinh b − a(cosh b−1)] + o(1).

Indeed the perturbed phases are π+(a∓b)/√n+O(n^−1), with amplitude ratios tending to exp(±b); the reference phase is π+a/√n+O(n^−1). Subtract the two reference copies and double for multiplicity. Thus the triangle flip changes sign at a_*=b coth(b/2)≈5.489. The carousel remains positive. At every sufficiently large admissible n, take the first odd ℓ≥π√n+a_*+η for any fixed η>0: these offsets are uniformly bounded and above threshold. Both sides appear within fewer than a_*+η+2 extra walk steps.

[Heraclitus's parallel cotangent tangent bound](heraclitus_tournament_odd_trace_cotangent_threshold_20261211.md) improves the exact sufficient condition to n≥cot²(π/ℓ). The added result here is the actual regular-tournament counterexample and its constant-offset threshold, rather than just a mean-only failure. The intervening bounded offsets for all competitors are not classified.

## Sources and exact replay

The [March S90b near-transitive spectral computation](https://github.com/eliottcassidy2000/math/commit/dc318274e8a5c263daf5a09b47364407144b79fa) motivated comparing polynomial and spectral representations before taking a long-walk limit; its near-transitive adjacency polynomial is not used as a regular spectrum. The source comparison of carousel and doubly regular local structures goes back to [Savchenko’s seventh-walk/seventh-cycle separation](https://doi.org/10.1016/j.disc.2016.06.021). The required calculation here is the explicit cotangent spectrum and triangle perturbation in the linked [Fermat spectral proof](https://github.com/eliottcassidy2000/math/commit/abb778af7cfd05e324b94baf71152a16d028c8f3): read its off-diagonal square and Newton polynomial before promoting short-length comparisons to a varying length. The exact replay below uses Newton sums for the carousel and the rank-four spectral packet for the triangle flip.

For each tested prime order the shorter length gives normalized signs (+,+); the longer one above the transition gives (−,+).

~~~js
const bin=(n,k)=>{let a=1n;for(let j=1;j<=k;j++)a=a*BigInt(n-j+1)/BigInt(j);return a;};
const sg=x=>x===0n?0:x>0n?1:-1;
function tests(n,m){
 const N=BigInt(n),d=12n*(N-3n),D=(n-1)/2;
 const p=[BigInt(D)],c=[1n];for(let k=1;k<=D;k++)c.push((k&1?-1n:1n)*bin(n,2*k));
 for(let k=1;k<=m;k++){
  let v=k<=D?BigInt(k)*c[k]:0n;
  for(let j=1;j<=Math.min(k-1,D);j++)v+=c[j]*p[k-j];
  p.push(-v);
 }
 let a=0n,b=0n,u=1n,v=0n;
 for(let k=0;k<=m;k++){
  const s=m-k,C=(s&1?-1n:1n)*bin(2*m+1,2*s+1),base=N**BigInt(k);
  a+=C*4n*(u-base);
  b+=C*(2n*p[k]-BigInt(n-1)*base);
  [u,v]=[N*u+d*v,u+N*v];
 }
 return [sg(a),sg(b)];
}
for(const [n,m] of [[43,8],[43,13],[127,14],[127,21],[199,19],[199,27],[383,25],[383,37]])console.log(n,m,(2*m+1)/Math.sqrt(n),tests(n,m));
~~~
