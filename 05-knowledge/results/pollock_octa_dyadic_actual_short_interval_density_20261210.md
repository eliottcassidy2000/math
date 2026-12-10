# Actual seven-octahedral sums in cube-root intervals and growing residue classes

There are absolute constants C,c>0 with the following property. For every sufficiently large X, choose one dyadic center a with a≍X^(1/3). In every interval [X,X+L] with C X^(1/3)≤L≤X, that center alone yields at least cL distinct **integers** represented by seven positive octahedral numbers (three centered pairs and a singleton). More generally, write a=2^k, M=g m with g a power of two and m odd. If g≤c a and C m X^(1/3)≤L≤X, then every residue class mod M contains at least cL/M such integers in [X,X+L]. In particular odd moduli may grow as a constant times L/X^(1/3). The center is chosen from X, before the residue class.

The proof gives an explicit macroscopic density profile and uses only Legendre's three-square criterion in the archimedean safe ball. This is a positive-density integer result, not full seven-octahedral coverage or a reduction of the finite gap in [Brady's theorem](https://doi.org/10.1112/jlms/jdv061). It is also distinct from the [preceding modular short-box bounds](pollock_octa_partial_reflection_tradeoff_20261210.md). Every integer counted here lies in the actual interval; none comes from reducing a larger sum modulo M.

## 1. The one-center chart is injective in its singleton label

Put O(x)=(2x³+x)/3 and B=6O(a)=4a³+2a. If 0≤Q≤(a−1)² is a sum of three squares, all coordinates in such a representation can be taken in absolute value ≤a−1. Thus every integer

    B + O(c) + 4aQ,       c≥1, 0≤Q≤Y=(a−1)²,

with Q satisfying Legendre's criterion, gives three positive symmetric pairs about a and one positive singleton. The three-square criterion removes precisely the positive integers 4^s(8t+7) with s,t≥0; Q=0 is allowed.

For a dyadic a the map c↦O(c) permutes residues modulo 4a: the difference quotient (2(c²+cd+d²)+1)/3 is odd. If two different c's give the same integer above, they differ by a nonzero multiple of 4a. But the difference of their octahedral values is at least O(4a)>4aY, since O is increasing and convex on the nonnegative reals. This contradicts the width 4aY of the Q window. Thus the c labels count **distinct represented integers**, not histories. No assumption is needed about uniqueness of the three squares of a particular Q.

## 2. Odd progression count with error depending on its length, not position

In any block of n consecutive parameters in an arithmetic progression of nonnegative Q with odd step m, the number of Q satisfying the three-square criterion is

    (5/6)n + O(log(2+n)),

uniformly over the starting position or m. Indeed for each s the bad set 4^s(8t+7) imposes one residue class on the progression parameter modulo 8·4^s. For levels with 4^s≤n, count each class with error O(1). All higher levels lie in the single common condition Q≡0 mod 4^s₀ for the first omitted level s₀, and therefore contain at most one observed parameter. Their putative densities total O(1/n). The distinct-level densities sum to Σ_s(8·4^s)^(−1)=1/6. This explains why the logarithmic error need not be log of the largest Q, a distinction that matters for intervals as short as the step size.

For a target residue r mod M=g m with g|4a, the congruence modulo g forces c into exactly one class c_r mod g (B is included in the fixed shift). Then the congruence modulo the odd m fixes Q in exactly one class mod m for every such c, independently of the three-square obstruction. Let K_g(t) count the positive c≡c_r mod g for which

    t−B−4aY ≤ O(c) ≤ t−B.

For real X and L, with X and X+L comparable to a³, summing the progression estimate over the eligible c gives

    #{charted integers N∈[X,X+L] : N≡r mod M}
      = (5/(24 a m)) ∫_X^(X+L) K_g(t) dt
        + O((a/g+1) log(2+L/(a m))).

The length of each clipped Q interval is its corresponding t-interval length divided by 4a, and rounding Q to its progression adds O(1). There are at most O(a/g+1) eligible c's anywhere in the interval, since O(c)≤O(a³). This estimate includes intervals touching a chart endpoint; endpoint double counting never occurs by injectivity.

## 3. Uniform cube-root windows and the density profile

For the theorem choose the largest dyadic a≤(X/8)^(1/3), so 8≤X/a³<64. For L≤X every t in the interval has t/a³∈[8,128]. The real interval of c's satisfying the two chart bounds has length ≍a, uniformly: after scaling c=a u, the upper and lower endpoints converge uniformly on this compact t range to

    ((3/2)(t/a³−4)_+)^(1/3),    ((3/2)(t/a³−8)_+)^(1/3).

Their difference has a positive minimum throughout [8,128]. For example uniformity follows by monotonic inversion of O(a u)/a³=(2/3)u³+u/(3a²); the baseline differs from 4 and total safe width from 4 by o(1). Choosing the constant in g≤c a small enough ensures K_g(t)≍a/g for every t and every c_r. The main term is ≍L/(g m). With R=L/(a m)≥C large, the error is O((a/g)log(2+R)) versus main ≍(a/g)R. This proves the claimed lower bound even at L a sufficiently large constant times a m.

For fixed real s>4 (or in bounded ranges using the positive-part formula) define

    Δ(s) = ((3/2)(s−4)_+)^(1/3)−((3/2)(s−8)_+)^(1/3).

For g=o(a), the formula above says the scaled relative density in the residue class converges to (5/24)Δ(s) in windows centered at s a³ with L=o(a³) and L/(a m)→∞. For macroscopic windows [s a³,t a³] the normalized count is

    (a³/M) · (5/24) ∫_s^t Δ(v)dv + o(a³/M)

whenever g=o(a), m=o(a²), uniformly in the residue; the progression error is small because R/log(2+R)→∞. For instance in [4a³,8a³] the relative density among all integers from this chart is exactly (5/32)·6^(1/3)+o(1). These are counts of the stated safe chart, not a claim that other representations are absent.

## Replay and archive controls

The replay independently generates the safe square values both by actual triples and by Legendre's excluded form, then checks that no singleton labels collide even across multiple c residue cycles.

~~~js
const O=n=>(2*n*n*n+n)/3;
let checked=0;
for(const a of [8,16,32]){
  const Y=(a-1)**2,B=6*O(a), vals=new Set();
  for(let p=0;p<a;p++)for(let q=0;q<a;q++)for(let r=0;r<a;r++){
    const Q=p*p+q*q+r*r;if(Q<=Y)vals.add(Q);
  }
  const legal=q=>{if(!q)return true;while(q%4===0)q/=4;return q%8!==7;};
  for(let j=0;j<=Y;j++)if(legal(j)!==vals.has(j))throw Error([a,j,"safe ball"]);
  const out=new Set();
  for(let c=1;c<=10*a;c++)for(const q of vals){
    const n=B+O(c)+4*a*q;
    if(out.has(n))throw Error([a,n,"repeated singleton label"]);
    out.add(n);checked++;
  }
}
console.log(checked,"actual integer labels checked");
~~~

- Earlier [Vitali-style octahedral patches](pollock_vitali_four_window_atom_20261203/README.md) retain the alignment of actual holes in separate integer windows. Here injective singleton labels instead certify that the windows counted in one chart have no double ownership.
- The [cubic norm replay](https://github.com/eliottcassidy2000/math/commit/77c37ff93567b629d1400fba643ffcaa49a7d28b) suggests combining congruence channels into the actual divisor. Here the powers of two belong to the singleton congruence; the odd step belongs to the square-sum register.
- The [folded blue-window inventories](https://github.com/eliottcassidy2000/math/commit/e09c91528e40bac9ef51840d1a19c2ed1136cff0) preserve counts at separate budgets. Here the clipped Q-window length, not the entire size of the center, prices the three-square counting error.
