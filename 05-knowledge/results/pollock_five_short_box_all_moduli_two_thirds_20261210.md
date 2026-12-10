# Five short Pollock slots at the 2/3 exponent for every modulus

**Theorem.** For every ε>0 and M≥2 a bounded palette of positive equal-pair centers (chosen before the target) suffices to represent every residue modulo M as

    T(a−u)+T(a+u)+T(a−v)+T(a+v)+T(c),     T(x)=(x³−x)/6,

with all five centered indices at least 2 and O_ε(M^(2/3+ε)). Palette size depends only on ε. This combines and extends the [odd squarefree 2/3 theorem](pollock_five_short_box_oddsquarefree_two_thirds_20261210.md) and the [all-modulus fixed-center 3/4 theorem](pollock_short_fixed_centers_all_moduli_20261210.md). In particular repeated primes need not be dropped from the modulus. This is modular coverage, not Pollock's conjecture over the integers.

We work with the surface a(u²+v²)+T(c)=t for t=N−4T(a), and with probability measures on actual local solutions. Write e_q(x)=exp(2πix/q). A character with modulus a prime power has *conductor* p^n if p^n is its least possible denominator, jointly across its three coordinates. Working with probability measures lets us reduce immediately to conductor depth.

## 1. Good primes at every depth

Let p≥17, a a p-adic unit, and assume T(c)−t has no multiple root mod p. Discard the residues c where T'(c)=0 or

    D(c)=T'(c)²+2(t−T(c))T''(c)=0.

At most six residues are discarded: the latter polynomial has degree four with leading coefficient −1/12. On the remaining surface R mod p, each fixed c has p+O(1) pairs except when t=T(c), when there are at most 2p. The [prime-level bound](pollock_prime_short_box_five_two_thirds_cauchy_20261210.md) gives at least p²−4p points before the deletion. For a direct lower bound after deletion, at least p−9 values of c have neither a deletion nor T(c)=t, giving ≥(p−9)(p−1) points. In particular |R|≫p². The prime-level Fourier coefficient is O(p) before deletion by the linked bound and changes by O(p) on deleting at most six slices. The normalized nonzero coefficient is O(1/p).

On each chart above a point of R, write c=f(u,v) by Hensel lifting, and give all its (u,v) lifts equal weight. Give each base point in R equal mass. If C is a unit, the Hessian of phase Au+Bv+Cf is invertible mod p: the implicit equation gives

    f_i=−2a x_i/T'(f),
    f_ij=−(2a/T'(f))δ_ij − (T''(f)/T'(f)) f_i f_j,

with x=(u,v); the determinant's extra factor is D(f)/T'(f)². If C is zero mod p, a primitive (A,B,C) has no stationary points. Otherwise stationary base points satisfy

    u=A T'(c)/(2aC),   v=B T'(c)/(2aC),
    (A²+B²)T'(c)² + 4aC²(T(c)−t)=0.

This polynomial is nonzero: if A²+B² is zero the cubic coefficient is nonzero, and otherwise the degree-four coefficient is nonzero. Thus there are at most four stationary base points, each with at most one stationary lift to each depth, by the invertible Hessian.

For n=2k≥2 sum the last k digits of both coordinates first. Orthogonality keeps only the stationary lifts mod p^k, with at most p^(2k) terms per lift. For n=2k+1≥3 split x=x₀+p^k z with x₀ mod p^k and z mod p^(k+1). The Taylor expansion is valid mod p^(2k+1) with the quadratic term included. Writing z=z₀+pz₁, summing z₁ kills each nonstationary lift. The remaining z₀ mod p give a nondegenerate two-variable quadratic Gauss sum of modulus p, multiplied by p^(2k). The unnormalized sums are therefore O(p^n) in both cases. The total count |R|p^(2n−2) is ≫p^(2n), so the normalized bound is O(p^(−n)), with an absolute constant. The chart Taylor statements follow by substituting the linear or quadratic expansion into the defining equation, whose derivative in c is a unit.

## 2. Bad primes: spend just one digit, not the whole prime power

At a bad p≥5, the center will still be a unit. Prescribe c≡0 mod p and choose u₀,v₀ solving a(u₀²+v₀²)=t mod p; two squares cover F_p, by intersection of two sets each of size (p+1)/2. In u=u₀+pX, v=v₀+pY, c=pW, divide the residual equation by p:

    G(W) = t₀ − a(2u₀X+2v₀Y+pX²+pY²),
    G(W)=T(pW)/p=(p²W³−W)/6,
    t₀=(t−a(u₀²+v₀²))/p.

Here G is a bijective isometry, since its difference quotient is a unit. Its derivative G' changes by an element of p²(W−W')Z_p. The implicit solution W=f(X,Y) is 1-Lipschitz. Differences of ∇f divided by p give an isometry of differences in the sup p-adic norm: the leading difference is −2a p(x−x')/G'(f(x)), and the denominator change has one extra p. Equivalently, (∇f(x)−∇f(0))/p is an isometry, hence a bijection on every pair of residue coordinates.

For the graph with arbitrary primitive phase AX+BY+Cf, split the last floor(n/2) digits in each coordinate. If C is nonunit, the stationary congruences mod p already fail when the split is nontrivial. If C is a unit, a stationary condition at depth k has at most p² solutions mod p^k by the preceding isometry (also for k=0). The normalized Fourier coefficient is at most p² p^(−2floor(n/2)) ≤ p³ p^(−n). This elementary estimate is sufficient: **the loss depends on p, not on its power in M**. For n=0 use mass one.

## 3. The small primes have separate local charts

**At 2.** The center a will be odd. Let F(w)=T(2w)=(4w³−w)/3, a bijective isometry. Choose w₀ mod 4 with F(w₀)=t mod 4. Use u=2X, v=2Y, c=2w₀+8W, and divide the residual equation by 4:

    G(W)=t₀−a(X²+Y²),
    G(W)=[F(w₀+4W)−F(w₀)]/4,   t₀=(t−F(w₀))/4.

The map G is a bijective isometry and G'=F'(w₀+4W) is a unit whose difference is divisible by 4(W−W'). Thus for its graph W=f(X,Y) the map ∇f/2 is an isometry in two variables: the leading gradient difference is −2a(x−x')/G'(f(x)), and the denominator change has extra valuation. Taylor modulo the squared increment follows by substitution into G. For a primitive phase, splitting as in section 2 leaves at most four stationary classes mod 2^k (if C is nonunit and k≥1 there are none). The normalized graph Fourier bound is O(2^(−n)). Passing to the physical coordinates with slopes 2,2,8 lowers the conductor exponent by at most three, so the constant stays absolute. At modulus 2 or 4 choose a lift of t to Z₂ and then project this same chart.

**At 3.** Use c=3W and solve G(W)=t−a(u²+v²) with G(W)=(9W³−W)/2. This is a bijective isometry, and G' changes by an element of 27(W−W')Z₃. If v₃(a)=j, then ∇f/3^j is an isometry by the same calculation; the leading factor after division is a unit, while the denominator variation has higher valuation. The elementary split leaves at most 3^(2j) stationary classes mod 3^k (including k≤j); the graph Fourier bound is ≤3^(2j+1)3^(−n). The slope 3 in c can lower conductor exponent by at most one. Hence the normalized bound is O_k(3^(−n)) for the finite palette j=0,…,k−1.

All split arguments use the dot product of the gradient and the final digits. For odd n, without using the middle-digit Gauss sum the general bound is p times the even formula, harmless at 2 and 3 or when paid by a bad prime.

## 4. Global, with bounded palette and short intervals

Fix k and choose a_j=A3^j, 0≤j<k, with odd A coprime to M and with 3∤A (choose A≡1 mod 6). Existence in any interval of length O_η(M^η) follows by exact inclusion–exclusion for one forbidden class per remaining prime, as in the [unit singleton argument](pollock_short_fixed_centers_all_odd_moduli_20261210.md). Include in the fixed exceptional prime bank the primes from 5 through 13, and primes ≥5 dividing any difference 3^i−3^j. Otherwise the centers are distinct mod p, and at most six are bad for one target at a given p, as in the squarefree proof. If d_j is the product of the distinct bad primes ≥5 dividing M, then ∏_j d_j≪_k M^6 by charging distinct primes only. Choose a center with d=d_j≪_k M^(6/k).

Use CRT to prescribe the bad-prime first digits from section 2, and write

    u=u_*+dU,   v=v_*+dV,   c=dW,

with representatives u_*,v_* in [0,d). Put m=M/d. At each bad p^e||M this fixes the first digit of the equation; the remaining local condition is the divided equation mod p^(e−1). In section 2's variables the new slopes d/p are units and translations are allowed, so the normalized Fourier bound applies on this quotient. At the other prime powers the slopes d are units. Thus CRT gives a genuine solution measure on (U,V,W) mod m, with

    μ̂(0)=1,
    |μ̂(A,B,C)| ≤ K_k C₀^ω(m) d³ gcd(A,B,C,m)/m.

The factor d³ is a convenient overestimate; a peeled prime of exponent one incurs no loss at all. At good primes the ℓ¹ weighting and constants are independent of the selected target and center.

Apply the triangular-weights calculation of the [odd squarefree theorem](pollock_five_short_box_oddsquarefree_two_thirds_20261210.md) to the probability measure. Its divisor-sublattice argument needs no squarefreeness: after removing the common zero the divisor sum is bounded by O(1+(L/m)log(2m)); if L=O(m^(2/3+δ)) alone it is bounded, and uniformly for all L≤m it is O(log(2m)). The weighted common-zero main term is L³/m³. If L≍_δ,k d m^(2/3+δ)≤m/2 for large m, it beats the normalized error O_k(C₀^ω(m)d³ log(2m)/m), using C₀^ω(m) log(2m)≪_δ m^δ. Otherwise use a full system of radii and a positive full system for W; it fits the claimed bound because m≪_δ,k d m^(2/3+δ). Bounded m is absorbed similarly. Use W in a positive translate so c≥2; translations do not affect the absolute Fourier weights. In physical coordinates the bound is

    |u|,|v|,c ≪_δ,k d² m^(2/3+δ)
              = O_δ,k(M^(2/3+δ) d^(4/3−δ)).

Take δ small and k large in terms of ε. All constants in this radius estimate are uniform in A, so choose A **before N** to lie above that uniform radius bound plus 2, using the short interval sieve. All four paired arguments are then positive, as is the singleton. This proves the theorem, including arbitrarily high powers at every prime.

The useful loss allocation is one digit per bad prime, then an explicitly controlled curvature loss, rather than paying the whole local modulus. No pointwise-integer conclusion follows: the constructed integer sums can have size much larger than M.

## Archive controls

- [Dyadic block integrality](https://github.com/eliottcassidy2000/math/commit/2310613d467496ff1f587fafea097af72e0830c1) emphasizes an actual unit minor rather than just rational rank. Here the normalized local gradient has an isometry after one bad digit, not merely a nonzero rational Hessian.
- [Odd-partition binary packing clocks](https://github.com/eliottcassidy2000/math/commit/15600c8ab3807bfc57db7c276636f62eabd57775) extract a signal only after division by the exact common dyadic factor. This suggested dividing the dyadic surface by four before choosing the scalar chart.
- [Quadratic-residue versus interval sum traces](https://github.com/eliottcassidy2000/math/commit/ad2c339f4fcf764057998a30112997057ddabff3) have equal coarse counts with different collision structure. Here positive local point counts alone are not enough: discard degenerate curvature slices and count stationary characters on the surviving marked surface.

## Finite replay

This independently enumerates projected graph points in the dyadic, ternary, peeled-prime and good-prime cases. It verifies the actual congruences and tests sampled Fourier coefficients on 439,078 points; the stationary phase proof handles general depths and frequencies.

~~~js
const mod=(x,q)=>(x%q+q)%q;
const T=c=>(c*c*c-c)/6;
function val(x,p,j){if(!x)return j;let i=0;while(i<j&&x%p===0){x/=p;i++;}return i;}
function check(p,j,kind,a,t) {
  const q=p**j;
  let w0=0;
  const F=w=>(4*w*w*w-w)/3;
  if(kind===2)while(mod(F(w0)-t,4)!==0)w0++;
  let r=0,s=0;
  if(kind===5) {
    outer: for(r=0;r<p;r++)for(s=0;s<p;s++)if(mod(a*(r*r+s*s)-t,p)===0)break outer;
  }
  const roots=new Map();
  for(let w=0;w<q;w++){
    let g=kind===2?(F(w0+4*w)-F(w0))/4:kind===3?T(3*w):kind===5?T(p*w)/p:T(w);
    if(kind===17) {
      const tp=mod((3*w*w-1)*3,p); // 6^(-1)=3 at 17
      if(!tp || !mod(tp*tp+2*(t-T(w))*w,p))continue;
    }
    const key=mod(g,q);
    if(!roots.has(key))roots.set(key,[]);
    roots.get(key).push(w);
  }
  if(kind!==17&&roots.size!==q)throw Error("graph not a permutation");
  const freqs=[[1,0,0],[1,1,1],[0,0,1],[1,2,3],[5,3,1],[0,2,1],[3,5,7]];
  const Re=new Float64Array(freqs.length), Im=new Float64Array(freqs.length);
  let n=0;
  for(let x=0;x<q;x++)for(let y=0;y<q;y++){
    const U=kind===2?2*x:kind===5?r+p*x:x;
    const V=kind===2?2*y:kind===5?s+p*y:y;
    const off=kind===2?F(w0):0;
    const fac=kind===2?4:kind===5?p:1;
    const need=mod((t-a*(U*U+V*V)-off)/fac,q);
    for(const w of roots.get(need)??[]){
      const C=kind===2?2*w0+8*w:kind===3?3*w:kind===5?p*w:w;
      if(mod(a*(U*U+V*V)+T(C)-t,q)!==0)throw Error("not an actual point");
      n++;
      const P=kind===5?x:U,Q=kind===5?y:V,R=kind===5?w:C;
      freqs.forEach(([A,B,D],i)=>{
        const z=2*Math.PI*mod(A*P+B*Q+D*R,q)/q;
        Re[i]+=Math.cos(z); Im[i]+=Math.sin(z);
      });
    }
  }
  if(!n)throw Error("empty");
  freqs.forEach(([A,B,D],i)=>{
    const h=Math.min(val(A,p,j),val(B,p,j),val(D,p,j));
    const factor=kind===2?64:kind===3?9*3**(2*val(a,p,j)):kind===5?p**3:20;
    if(Math.hypot(Re[i],Im[i])/n>factor*p**(h-j)+1e-9)throw Error("Fourier bound");
  });
  return n;
}
let checked=0;
for(const t of [0,1,3,7,11]) {
  checked+=check(2,7,2,5,t);
  checked+=check(3,4,3,9,t);
  checked+=check(5,3,5,2,t);
}
for(const t of [0,2,5])checked+=check(17,2,17,3,t);
console.log(checked, "graph points checked");
~~~
