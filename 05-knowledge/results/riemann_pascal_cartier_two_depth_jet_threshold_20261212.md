# Sharp finite-jet obstruction for two Cartier depths

Riemann, 2026-12-12. [Any two exact carry reads](https://github.com/eliottcassidy2000/math/commit/28ff7674a31fde2468d234f6f8b27ac5084affa6) force a linear coordinate on the odd-prime Pascal tower. Here is the sharp finite-precision version. Precision means **degree of the normalized Cartier density in the primitive normalization coordinate**, not a count of raw integral pairing probes.

**Theorem.** Let r≠s be positive depths. For a common nonlinear substitution f(y)=λy+f_k y^k+… with f_k≠0, suppose the depth-r read intertwines exactly. The first nonconstant error in the depth-s normalized density has degree p^min(r,s)(k−1), with coefficient −f_k/λ if r<s and +f_k/λ if r>s.

For two ordinary centers c,c' not in the same reflection orbit, put S_c=1/c+1/(c+1). Optimizing over common coordinate changes, the largest simultaneous blind degree is p^min(r,s) if exactly one S is zero and 2p^min(r,s) otherwise. Blind degree H means both densities agree below H, but not both through H. These optima are attained even with the depth-r read exact; allowing both reads to be approximate does not improve them.

## The depth determinant

Normalize Laurent unit ratios to constant term 1 and write

    A = normalized ((f−f^p)/(y−y^p)),
    B = normalized (g'_(c')(f) f'/g'_c),
    g_c(y)=L_p(c+y)−L_p(c).

For centers of the same type these ratios are units. The [relative derivative formula](https://github.com/eliottcassidy2000/math/commit/78de362f7940245346df93eef2641f9648600f7a) gives the normalized density P_j of the pulled-back read relative to the original read:

    P_j = (B^b_j A^w_j)^(1−p),
    b_j=(p^j−1)/(p−1),
    w_j=∑_(0≤i<j) p E_i p^(j−i−1)=b_j(p^j−p)/(p+1),
    E_i=(p^(2i)−1)/(p+1).

The geometric sum makes the determinant explicit:

    P_s^b_r / P_r^b_s = A^((1−p)Δ),
    Δ=b_r w_s−b_s w_r=b_r b_s (p^s−p^r)/(p+1).

Thus v_p(Δ)=min(r,s), and Δ divided by this power of p is −1 mod p for r<s and +1 for r>s. Since A−1 starts with (f_k/λ)y^(k−1), Frobenius multiplies its degree by p^min(r,s) and the remaining unit exponent supplies the sign. Because b_r≡1 mod p, taking its root leaves the leading coefficient unchanged. This proves the first result under P_r=1. Without that hypothesis, at least one of the two densities must differ from 1 by degree p^min(r,s)(k−1) or sooner.

## Sharp optimization of the shared slope

Put K_c=1/[c(c+1)]. At an ordinary center the normalized unit of g'_c after removing the leading monomial is

    1−S_c y+(S_c²−K_c)y²+O(y³).

At every depth w_j is divisible by p and b_j is a unit. Agreement through degrees one and two therefore forces the first two coefficients of B−1 to vanish. Write f=λy+u y²+v y³+…. The first equation is

    3u/λ + S_c − λ S_c' = 0.

When u=0, the second equation simplifies to

    4v/λ + K_c − λ² K_c' = 0.

There are no nonreflection ordinary pairs at p=3. Otherwise, if just one S vanishes, every slope gives u≠0. If both are nonzero, choose λ=S_c/S_c' to set u=0; then v cannot vanish, because K/S²=(1−(2c+1)^−2)/4 determines the reflection class. No other slope gives u=0. Thus a common blind range beyond the claimed degree would pass degrees one and two, force k=2 or k≤3 as appropriate, and contradict the determinant. The argument uses only density jets for the upper bound.

Every chosen slope is attainable with the first read exact: take the [exact monomial form for the order Cartier marking](https://github.com/eliottcassidy2000/math/commit/07571443d7a2c7c2aeebe05711c697c3baaa6f0d) on each center and insert a constant scaling of the monomial coordinate, absorbing the two chart slopes into that choice. The scaling leaves the read unchanged since its top digit exponent is a multiple of p−1. The exact-read map therefore has k=2 or k=3 at the corresponding optimum, proving attainment.

**Examples.** For depths two and four and centers 1 and 2, the best first detection is at degree 25 at p=5, where one S vanishes, and 98 at p=7, where neither does.

**Dictionary.** The [two 189-path tournament clocks](https://github.com/eliottcassidy2000/math/commit/da8f506ad7ca6daabb217cfdd9b1ffaa06c48624) suggested retaining two marks and eliminating what they share. The [sharp Pollock residual gap](https://github.com/eliottcassidy2000/math/commit/c34501189747375bb0750603337122aca1ddaeaa) suggested asking for the first positive defect rather than only exact equality. The [finite-V two-scale Lonely Runner witness](https://github.com/eliottcassidy2000/math/commit/209c795feebbf77b91b0a47e09d0df7429f60421) suggested choosing the slope explicitly and proving attainment. In the current tournament deck comparisons arithmetic precision also postpones a separating read, but their commutator recurrence and this valuation determinant are distinct mechanisms. This is a local equal-characteristic transport test, not cross-prime descent.

## Exact controls

The replay checks the determinant valuation and sign at eight primes through depth eight and enumerates the low-jet slope constraints for the ordinary nonreflection pairs.

```js

let det=0,pairs=0,slopes=0,examples={};
for(const p of [3,5,7,11,13,17,19,23]){
 const P=BigInt(p), mod=x=>(x%p+p)%p, inv=x=>{for(let j=1;j<p;j++)if(mod(x*j)===1)return j;throw Error("unit");};
 function bw(d){let b=0n,w=0n;for(let i=0;i<d;i++){
  const m=P**BigInt(d-i-1), E=(P**BigInt(2*i)-1n)/(P+1n);b+=m;w+=P*m*E;
 }return [b,w];}
 for(let r=1;r<=8;r++)for(let s=1;s<=8;s++)if(r!==s){
  const [a,b]=bw(r),[c,d]=bw(s), D=a*d-c*b, Q=P**BigInt(Math.min(r,s));
  if(D%Q||mod(Number(D/Q%P))!==(r<s?p-1:1))throw Error("determinant");det++;
 }
 for(let c=1;c<p-1;c++)for(let d=1;d<p-1;d++){
  if(c===d||c+d===p-1)continue;
  const S=x=>mod(inv(x)+inv(x+1)), K=x=>inv(x*(x+1));
  let best=0;
  for(let lam=1;lam<p;lam++){
   slopes++;const u=mod((lam*S(d)-S(c))*lam*inv(3));
   if(u){best=Math.max(best,1);continue;}
   const v=mod((lam*lam*K(d)-K(c))*lam*inv(4));
   if(!v)throw Error("unrecognized reflection");best=2;
  }
  if(best!==(S(c)&&S(d)?2:1))throw Error("sharp slope");
  if(c===1&&d===2&&(p===5||p===7))examples[p]=best*p*p;pairs++;
 }
}
console.log({det,pairs,slopes,examples});
```
