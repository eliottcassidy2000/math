# One Pollock center at every modulus, even at critical cubic targets

Let T(x)=(x³−x)/6. For every ε>0 and modulus M, a **single** positive center a=O_ε(M^(2/3+ε)), chosen before the target, suffices for

    N ≡ T(a−u)+T(a+u)+T(a−v)+T(a+v)+T(c) mod M

with all five centered indices positive (at least 2) and O_ε(M^(2/3+ε)). This removes the finite center palette from the [previous all-modulus 2/3 theorem](pollock_five_short_box_all_moduli_two_thirds_20261210.md). It also gives an asymmetric box: for a fixed 1/2≤α≤2/3 one can choose a=O_ε(M^(α+ε)) and c=O_ε(M^(2−2α+ε)), independently of the target except for the selection of c. For prime powers the equal-box bound is O(M^(2/3)) with an absolute implied constant. These are congruences, not pointwise integer Pollock.

## 1. The critical target becomes nondegenerate after recentering

Consider S: a(u²+v²)+T(c)=t over F_p for p≥5 and a unit. We show that its complete unnormalized Fourier coefficients at nonzero frequencies are O(p), for **every** t.

As in the [prime Fourier proof](pollock_prime_short_box_five_two_thirds_cauchy_20261210.md), introduce a multiplier s for the equation and evaluate the two quadratic Gauss sums. The nonzero-frequency remainder, up to a scalar of modulus one, is

    Σ_(s≠0,c) e_p(s(T(c)−t)+C c−K/s),
    K=(A²+B²)/(4a),

where A,B,C are the physical frequencies. If K=0, sum s first; the at-most-three roots of T(c)=t give an O(p) bound after subtracting the complete c-character sum. If K≠0 and T(c)−t has no multiple root, the preceding proof applies.

Otherwise there is a unique repeated root r, because the cubic cannot have two double roots and cannot have a triple root (T''(c)=c and T'(0)≠0). It is therefore F_p-rational; moreover r≠0. Translate c=r+x, so

    T(r+x)−t = x²(x+3r)/6.

This is the only change needed. The repeated root has moved onto x=0, outside the torus; that one slice has cost at most p−1. On the torus (s,x), the Newton polytope is the convex hull of the support **and the origin**. Its two edges away from the origin have face polynomials

    −K/s+s x³/6,     and     s x²(x+3r)/6.

The first has nonvanishing x-derivative there; on the second a simultaneous zero of both derivatives would require a multiple **nonzero** root of x²(x+3r), and the only nonzero root is simple. Each vertex face is a monomial with an exponent nonzero mod p. If C≠0 its support point (0,1) is not on either of the two outer faces; the lower edges contain the origin. Thus the translated phase is nondegenerate in [Denef–Loeser, Theorem 1.3](https://webusers.imj-prg.fr/~francois.loeser/inv91.pdf#page=2). The normalized polygonal area is at most six, exactly as in the generic argument, giving at most 6p on the torus, hence O(p) with the slice restored. Translation contributed only the constant phase e_p(Cr). It is not necessary to change the physical center or the physical singleton window to use this complete-sum estimate.

## 2. Preserve this estimate at higher depth without a target-dependent palette

Choose a coprime to 6M. For p≥17 remove the at most six c-slices where T'(c)=0 or D(c)=T'(c)²+2(t−T(c))T''(c)=0, just as in the [good-chart lifting argument](pollock_five_short_box_all_moduli_two_thirds_20261210.md#1-good-primes-at-every-depth). Each slice has O(p) points and the remaining set has ≫p², using (p−9)(p−1) as in that proof. Section 1 supplies the conductor-p O(p) Fourier estimate at all targets now, including the formerly excluded t. The chart Hessian, the stationary quartic with at most four possible c values, and the two-variable middle-digit Gauss sum do not require the cubic to have simple roots; they require only the marked nonzero derivative and Hessian conditions already imposed on the retained points. They therefore give normalized O(p^(−n)) at every joint conductor p^n.

For p=2,3 use the explicit graph measures in the [small-prime part of that argument](pollock_five_short_box_all_moduli_two_thirds_20261210.md#3-the-small-primes-have-separate-local-charts), now with a a unit at both primes. For p=5,7,11,13 use its one-digit graph in physical coordinates: take c=0 mod p, and u₀,v₀ with a(u₀²+v₀²)=t mod p, and use u=u₀+pX, v=v₀+pY, c=pW. Work with the divided equation in X,Y,W. Its normalized bound O(p³p^(−n)) at graph conductor p^n was proved there; the physical slopes p lower a character's conductor by at most one, costing at most a factor p. A depth-one physical character is covered by the trivial bound. This incurs only one absolute constant per fixed small prime and does not require peeling a divisor from the CRT or making the center depend on the target.

Tensor the local probability measures by CRT. The resulting genuine solution measure modulo M has common zero mass one in the Fourier convention and satisfies, for some absolute C₀,

    |μ̂(A,B,C)| ≤ C₀^ω(M) gcd(A,B,C,M)/M

at every frequency. Multiplication by CRT units does not change any local conductor. No factor depending on the critical targets occurs.

## 3. Short boxes, including unequal side lengths

Take triangular weights of length L in the two radius coordinates and H in the singleton coordinate, with 1≤L≤H≤M/2. Their Fourier masses at zero are L,L,H. An arbitrary real-space integer translate of the singleton window changes only Fourier phases. On nonzero frequencies that are multiples of d|M the respective transform masses satisfy

    U_S(d) ≪ min(M/d, M²/(S d²)),     S=L,H.

In the divisor-sublattice bound for the error, each divisor d costs d, and the normalization from Fourier inversion and the local measure is M^(−4)C₀^ω(M). Remove the common zero and expand the remaining product into terms with one, two, or three nonzero-mass factors. With three, after dividing the weighted mass by M³ the bound summed over d is O(Σd⁻²). With two, use U_S≤M/d and the remaining zero mass ≤M, giving O(Σ_(d|M)1/d). With one use U_S≤M²/(S d²). The quotient of the other two zero masses by S is H if S=L, or L²/H if S=H, hence is at most M. This gives the same O(Σ_(d|M)1/d). Since Σ_(d|M)1/d≤2^ω(M), the nonzero Fourier contribution is O(C₁^ω(M)/M) for an absolute C₁. The common-zero main term is L²H/M³. In particular a box is hit whenever

    L² H ≥ C₂^(1+ω(M)) M²

for a sufficiently large absolute C₂.

In the equal box take L=H of size C₃^(1+ω(M)) M^(2/3). This is ≤M/2 for large M because ω(M)=o(log M) (the product of ω distinct primes is at least (ω+1)!), and yields the stated subpower overhead and the absolute prime-power claim. For the asymmetric result use H of size M^(2−2α), capped at M/2, and L of size C₄^(1+ω(M)) M^α, increasing H if necessary to retain H≥L. At α=2/3 use the equal box. Small bounded M can be absorbed by using a complete set of representatives. Select the same a for every target with a≥L+2 in a short interval and coprime to 6M: for each distinct prime divisor the forbidden residue is zero, and inclusion–exclusion has error ≤2^ω(6M) while the main density is ≥2^(−ω(6M)). An interval of length 2·4^ω(6M) suffices and is subpower. Use a positive singleton window, and recover the five terms by T(a−u)+T(a+u)=2T(a)+au². This proves the claims.

## Critical-target replay and archive controls

The check finds the critical roots at several primes, verifies the translated identity and simple nonzero root directly, and tests sampled Fourier coefficients at their actual critical targets. It does not substitute for the Newton-polytope theorem.

~~~js
const mod=(x,p)=>(x%p+p)%p;
let cases=0, samples=0;
for(const p of [11,13,23,37,47,61,71]) {
  const inv6=Array.from({length:p},(_,i)=>i).find(i=>i*6%p===1);
  const T=x=>mod((x*x*x-x)*inv6,p);
  const roots=Array.from({length:p},(_,i)=>i).filter(r=>mod(3*r*r-1,p)===0);
  for(const r of roots){
    const t=T(r); cases++;
    for(let x=0;x<p;x++){
      if(mod(T(r+x)-t-x*x*(x+3*r)*inv6,p)!==0)throw Error("bad translation");
      if(x!==0&&T(r+x)===t&&mod(3*(r+x)*(r+x)-1,p)===0)throw Error("nonzero repeated root");
    }
    for(const a of [1,2,p-1]){
      const pts=[];
      for(let u=0;u<p;u++)for(let v=0;v<p;v++)for(let c=0;c<p;c++)
        if(mod(a*(u*u+v*v)+T(c)-t,p)===0)pts.push([u,v,c]);
      for(const [A,B,C] of [[1,0,0],[0,0,1],[1,1,1],[3,2,1],[1,2,3],[0,2,1]]){
        let re=0,im=0;
        for(const [u,v,c] of pts){
          const theta=2*Math.PI*mod(A*u+B*v+C*c,p)/p;
          re+=Math.cos(theta);im+=Math.sin(theta);
        }
        if(Math.hypot(re,im)>7*p+1e-8)throw Error("sample Fourier bound");
        samples++;
      }
    }
  }
}
console.log({cases,samples});
~~~

- The [ramified Pisano attachment](https://github.com/eliottcassidy2000/math/commit/94f5716c76a1056590bd70acd8cefc15f41654f2) separates genuine ramified exceptions from their coordinate presentation. Here the double root stays in the polynomial, but moves out of the relevant torus.
- The [Moser spindle field tags](https://github.com/eliottcassidy2000/math/commit/2d46f3a9174e1079f103acc40ef32ba5a9be66e8) suggest checking the field of a coordinate change before using it. The critical shift here is rational over the exact residue field because the repeated root is unique.
- The [March Pfaffian replay](https://github.com/eliottcassidy2000/math/commit/4032cec5365dbb5edd89be854f4da72b2983081d) distinguishes a useful compressed observable from a lost mark. Here the shift preserves complete Fourier absolute values, but the curvature slices still need to be tracked at higher conductor.
