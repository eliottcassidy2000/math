# Worst-case quartic marked lifts at fixed-core prime-power precision

Fix an odd positive squarefree center C and a positive fixed core D₀ containing the required dyadic precision. For precision N=D₀ℓ^e with ℓ odd, ℓ∤D₀, and outside a fixed finite set of bad primes, **every admissible fully marked conflict has a positive distinct lift of height O_(C,D₀)(N⁴)**, uniformly in e≥1. Through height M≥K_(C,D₀)N⁴ each mark also has ≫_(C,D₀)√M/N² disjoint lifts. This is a worst-case result for this modulus shape. It neither gives quartic height at general products of growing primes nor matches the known height lower bounds.

The previous [deterministic two-coordinate construction](https://github.com/eliottcassidy2000/math/blob/26b7d70aaa8d50a895d1cc400a07688155d7802a/research/square_sum_marked_conflict_two_coordinate_sieve_log_lift_20261214.md) fixes a single residue column, and its log overhead can be necessary for such a *column*. The [typical result](https://github.com/eliottcassidy2000/math/blob/2c5888e192cb992c3278fd95b8be9397e77500f9/research/square_sum_typical_marked_lift_quartic_primitive_grid_tail_20261214.md) averages that obstruction. Here we instead choose the column among all conjugators of the *same mark*.

## 1. The entire first-column fiber is a conic

Put D=2C and Q=ℓ^e. Start from a bounded seed T₀=[[y₀,u₀],[v₀,−y₀]] with v₀<0, as in the [positive-cone construction](https://github.com/eliottcassidy2000/math/blob/a14829c61533d0ab328fe028e8e7b346938463c9/research/square_sum_marked_conflict_height_four_positive_conjugator_20261214.md). Choose one available mod-N conjugator and keep its first column fixed modulo D₀. Exclude primes dividing 2D or any of the finitely many v₀ values after fixing these seed charts. If T represents the marked target, modulo Q the possible first columns x satisfy exactly
```
q_T(x)=det(x,Tx)=v₀.
```
In fact the uniquely determined second column is (Tx−y₀x)/v₀; the determinant is one by the displayed equation, and T²=D I ensures that this second column transforms as prescribed by T₀. The form has determinant −D: for T=[[y,u],[v,−y]] it is v a²−2yac−u c². Thus it is nondegenerate mod ℓ and the right side is a unit.

## 2. A complete conic bound, including nonprimitive frequencies

Let S_Q(m) sum exp(2πi m·x/Q) over q_T(x)=v₀. The zero term is S_Q(0)=ℓ^(e−1)(ℓ−χ_ℓ(D)), by the finite-field binary quadratic count and smooth lifting. For m≠0, with j=min(v_ℓ(m₁),v_ℓ(m₂),e), the bound is
```
|S_Q(m)| ≤ 2 sqrt(Q) ℓ^(j/2).
```
For a primitive frequency, expand the equation by additive orthogonality. A nonunit equation multiplier contributes zero by translating one coordinate by Q/ℓ. Diagonalize the nondegenerate binary form over Z/Q and complete two squares for each unit multiplier. The product of the quadratic Gauss factors has modulus Q and is independent of that multiplier up to a fixed common phase (the dimension is even). The remaining sum is a Kloosterman sum with one unit parameter −v₀. Apply [Weil at the prime](https://www.renyi.hu/~gharcos/weil.pdf) and the classical [Salié prime-power evaluation](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/2C9EFF0FA6F3BC1DB80D47C4F37844BB/S000843950006032Xa.pdf/the-kloosterman-sum-revisited.pdf) at higher powers. If the second parameter is nonunit, the prime sum is −1 and higher-power sums vanish by the last-digit translation. For a frequency divisible by ℓ^j, the phase descends to Q/ℓ^j and every point has precisely ℓ^j lifts on the smooth conic. This proves the stated inequality with no growing power-of-log loss.

## 3. Smooth the primitive-column sieve at its square-root split

Take fixed nonnegative smooth coordinate weights φ(a/N),ψ(c/N), bounded by one and supported, for example, in (−7.5,−7) and (2,2.1), strictly inside −4<a/c<−3. Write I=(∫φ)(∫ψ)>0. For a prime p∤D₀Q, ask that both coordinates be divisible by p in addition to their fixed residues modulo D₀. This is a separate arithmetic progression of step D₀p in each coordinate. Upon writing x=x_p+D₀p·t, the conic in t modulo Q is an invertible affine image of the old conic; the Fourier bound is unchanged because multiplication by D₀p is an ℓ-adic unit.

For p≤R=sqrt(Q log Q), periodize each coordinate weight in t modulo Q. By Poisson summation its normalized Fourier coefficients satisfy, for least absolute frequency residues m and fixed A≥3,
```
|Ŵ(m)| ≪_A p^(−1) (1+|m|/p)^(−A),    Ŵ(0) = (∫φ)/p+O(1/Q)
```
and the same for ψ. The analogous statement with p=1 counts all columns. In particular the absolute sum over nonzero frequencies divisible by ℓ^j is O(ℓ^−j); this follows by summing a decreasing bound with mesh ℓ^j. For the two-dimensional coefficient product the sum over nonzero frequency vectors divisible by ℓ^j is O(ℓ^−2j+ℓ^−j/p). Multiply by ℓ^(j/2) and sum the resulting two geometric series. This gives a uniform O(√Q) error for the weighted count, rather than the O(√Q log²Q) from sharp boxes. The total weight of points hit by primes p≤R is therefore at most
```
I S_Q(0) Σ_(p≤R) 1/p² + O(√Q π(R)) = I S_Q(0) Σ_(p≤R) 1/p² + o(Q).
```
The sum is less than one, even if all integers ≥2 are included; primes dividing D₀Q cannot spoil a point because the core column is primitive and v₀ is a unit at ℓ.

For primes p>R, divide both coordinates by p. The resulting nonzero pair x' is in a box of size O_(D₀)(Q/R), hence there are O_(D₀)((Q/R)²) pairs. Each pair can come from only O_(D₀)(1) primes: p² q_T(x')=v₀ mod Q has either zero or at most two residues p mod Q, and p≪_(D₀)Q by the original box. Thus their total count is O_(D₀)(Q/log Q)=o(Q). The two estimates leave ≫Q weighted primitive columns uniformly in the mark. In particular there is a primitive integral column in the fixed positive-output cone, of size O(N).

## 4. Complete the mark and obtain the physical lift

Use the conic formula for the second column mod Q and the original chosen conjugator mod D₀, then CRT. Complete the primitive integral column to a determinant-one integral matrix G₀ of size O(N) using Bézout. The remaining modular adjustment is a shear t in one residue class modulo N. In the inherited cone the leading coefficients of both roots and the witness are positive, and the first root is uniformly larger than the second. A sufficiently large t=O_C(N) in the prescribed residue class therefore gives height O(N⁴). Taking a short relative interval of positive shears up to a sufficiently small multiple of √M/N gives the matching count, exactly as in the positive-cone construction. No search over changing seed charts is needed after choosing the seed.

## Replay and archive transfers

The finite replay checks 217 center-23 cases with successful cone searches, using BigInt for the exact mark and quadratic equation. Its finite failures are skipped; existence for all sufficiently large Q is supplied by the sieve proof, not the replay.

```js
const mod=(a,n)=>(a%n+n)%n;
const eg=(a,b)=>{if(!b)return [a,1n,0n];const [g,x,y]=eg(b,a%b);return [g,y,x-(a/b)*y];};
const unit=(a,b)=>{const [g,x,y]=eg(a,b);return g===-1n?[1n,-x,-y]:[g,x,y];};
const inv=(a,n)=>{const [g,x]=unit(a,n);if(g!==1n)throw Error("inverse");return mod(x,n);};
const mm=(A,B)=>[A[0]*B[0]+A[1]*B[2],A[0]*B[1]+A[1]*B[3],A[2]*B[0]+A[3]*B[2],A[2]*B[1]+A[3]*B[3]];
const mi=A=>[A[3],-A[1],-A[2],A[0]], det=A=>A[0]*A[3]-A[1]*A[2];
const conj=(A,T)=>mm(mm(A,T),mi(A));
const seed=conj([1n,0n,2n,1n],[1n,45n,1n,-1n]);
const d=2n;
let cases=0;
for(const q of [5n,7n,9n,11n,25n,49n,81n,121n,125n,343n,625n,2401n]) {
 if(unit(seed[2],q)[0]!==1n)continue;
 const N=d*q, vi=inv(seed[2],q);
 const crt=(r,s)=>r+d*mod((s-r)*inv(d,q),q);
 for(let i=0n;i<8n;i++)for(let j=0n;j<8n;j++){
  const g=mm([1n,2n*i,0n,1n],[1n,0n,2n*j,1n]), T=conj(g,seed).map(x=>mod(x,q));
  let pair=null;
  for(let c=2n*N+mod(g[2],d);c<=21n*N/10n+d&&!pair;c+=d)
   for(let a=-15n*N/2n+mod(g[0]+15n*N/2n,d);a<=-7n*N;a+=d){
    if(mod(T[2]*a*a-2n*T[0]*a*c-T[1]*c*c-seed[2],q)!==0n)continue;
    const [D,x,y]=unit(a,c);if(D===1n){pair=[a,c,x,y];break;}
   }
  if(!pair)continue;
  const [a,c,x,y]=pair;
  const b=crt(mod(g[1],d),vi*((T[0]-seed[0])*a+T[1]*c));
  const h=crt(mod(g[3],d),vi*(T[2]*a-(T[0]+seed[0])*c));
  const C=[a,b,c,h], G0=[a,-y,c,x];
  if(mod(det(C)-1n,N)||conj(C,seed).some((v,j)=>mod(v-conj(g,seed)[j],N)))throw Error("conic completion");
  const t=mod(mm(mi(G0),C)[1],N)+8n*N, G=mm(G0,[1n,t,0n,1n]), B=conj(G,seed);
  if(det(G)!==1n||B.some((v,j)=>mod(v-conj(g,seed)[j],N))||(B[1]-B[2])%2n)throw Error("mark");
  const X=(B[1]+B[2])/2n,Y=B[0],Z=(B[1]-B[2])/2n;
  if(!(X>Y&&Y>0&&Z>0&&X*X+Y*Y-Z*Z===46n))throw Error("positivity");
  cases++;
 }
}
console.log(cases);
```

- [Knight Paley torus](https://github.com/eliottcassidy2000/math/blob/c76dac97681b4ec10300978fff056ac21f246f31/05-knowledge/results/sixes_and_sevens_20261006.md): retain the action within the fiber rather than freezing a particular column.
- [Smith/repunit bridges](https://github.com/eliottcassidy2000/math/blob/74586119df6c2836363f080cd5c5ab331e4c78a3/05-knowledge/results/session218_smith_repunit_totient_20261107/README.md): keep the fixed arithmetic core and the varying prime-power part distinct until the final CRT.
- [Pollock two-shift conic observer](https://github.com/eliottcassidy2000/math/blob/4695920c997a432a049ba927f980276b6e68e40d/05-knowledge/results/fermat_gap_pollock_elliptic_correlation_weil_20261210.md): use the quadratic chart as an exact correlation read, not a numerical analogy; here its complete Fourier coefficients pay the real primitivity bill.

## Addendum: a slowly increasing number of prime factors is allowed

In fact the same worst-case bound holds for N=D₀Q with any Q coprime to D₀ and the fixed set of bad primes, provided, for some fixed η>0,
```
ω(Q) ≤ (2/3−η) log₂ log Q.
```
Prime powers contribute only one to ω(Q); there is no restriction on exponents. The constant can depend on η.

Write w=ω(Q). By CRT the count on the full conic satisfies S_Q(0)=Q∏_(ℓ|Q)(1−χ_ℓ(D)/ℓ)≫_ε Q exp(−εw). The complete nonzero-frequency bound from the prime-power case multiplies to
```
|S_Q(m)| ≤ 2^w sqrt(Q) sqrt(gcd(Q,m₁,m₂)).
```
When a component frequency vanishes, its zero term satisfies the corresponding bound since its conic count is at most 2 times the local modulus. The smoothed box applies without change. Bound sqrt(gcd) by the sum of sqrt(h) over divisors h of the gcd. The weighted summation now costs at most
```
Σ_(h|Q) [h^(−3/2) + h^(−1/2)/p] ≪_ε exp(εw)
```
for each external p, including p=1. The first sum is bounded by ζ(3/2); for the second use ∏_(ℓ|Q)(1−ℓ^(−1/2))^(−1) and separate a fixed initial set of primes. The same fixed-small-prime argument justifies the displayed lower bound for S_Q(0). Thus the small-prime Fourier error is O_ε(2^w exp(εw)√Q π(R)). The large-prime proof has at most 2^w rather than two admissible p residues per quotient pair, and is otherwise identical, giving O(2^w(Q/R)²). Choose R=√Q(log Q)^(1/3). After dividing by the guaranteed full conic count, both errors are O_ε(2^w exp(2εw)/(log Q)^(2/3)), which tends to zero under the stated bound with ε sufficiently small in terms of η. The small-prime main-term budget remains strictly below the whole weight. This still leaves arbitrary products, such as a growing primorial, outside the result.
