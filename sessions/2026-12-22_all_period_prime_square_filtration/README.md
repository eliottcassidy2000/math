# All-period prime-square pointwise filtration

2026-12-22. [Previous prime-square calculation](https://github.com/eliottcassidy2000/math/commit/63fd4196afb546601287ecaba2a1bb78a6b1be4a) was exact on the p^2-cycle; its statement that the nine-clock saturates at 6561 from degree 14 refers to the FIXED period-nine sector only. As [Gauss's all-depth binary coherent calculation](https://github.com/eliottcassidy2000/math/commit/8f439db7ba842a8047efe47b993ee60cbc21eb79) demonstrates, denominator 9 does not imply period 9. Here we close the unrestricted all-depth pointwise p^2 alphabet count and make the degree<=16 period justification explicit.

Let A be any section F_p -> Z/p^2 that sends zero to zero. Consider all periodic f: Z -> A with f(0)=0 and Delta^(d+1) f=0 mod p^2 (equivalently integer-valued Newton polynomial degree <=d over Z/p^2). Let T be the largest power of p <= d+1. If T=1 the count is 1. Otherwise the exact count is
    p^[min(T,d+1-T+T/p)-1].
This is for one all-residue pointwise alphabet, not an arbitrary subset of that alphabet. In particular the count is independent of representative choices.

Proof. Coefficients are killed by p^2, so binomial translation supplies a p-power period (e.g. p^(2+floor(log_p d)) for d>=1). For any such period P=p^k, k>=1, put N=P/p. The binomial valuation v_p(C(P,j))=k-v_p(j) for 0<j<P follows from Lucas applied to C(P-1,j-1). Thus the period relation modulo p^2 is
    Delta^P f = -p Delta^N V(Delta)f,
where V has constant coefficient C(P,N)/p mod p, a unit. Over F_p the shift is a cyclic nilpotent Jordan block for Delta, so V is invertible. If d+1<P, the left side vanishes and this forces the reduced word to have period dividing N. Since A has exactly one lift per residue, f itself has period dividing N. Descend once per oversized period until P<=d+1. Hence every allowed f has period dividing T. Conversely on the T-cycle the equation is exactly
    Delta^(d+1) f=0 iff Delta^(d+1-T+T/p) times the reduction vanishes.
This kernel has dimension min(T,d+1-T+T/p) over F_p; the anchored value f(0)=0 removes one dimension. Every reduced word in the kernel lifts uniquely and the same relation proves the lift qualifies.

Consequences:
- Fresh exact period p^k first appears at degree p^k, whereas a full period-p^k alphabet bank saturates at degree 2p^k-p^(k-1)-1. At intermediate d the total above counts both old and new periods; subtract p^(p^(k-1)-1) for the primitive period-p^k count. In contrast, Gauss's binary coherent subset enters period 3^k at degree 4*3^(k-1), not 3^k.
- For the pointwise signed decimal 9 channel: degree 14..26 is the saturated period-nine count 6561; d=27 enters period 27 at count 19683; d=28..44 grows as 3^(d-18), reaching 3^26 at 44. Degree 45..80 stays at that count, then new period 81 enters at degree 81.
- The earlier full stable T_d census through d=16 is unchanged: any potential period 27 or higher must descend, since d+1<=17<27. The 101 moment exclusion remains independent. No assertion about full T_d at d>=17 is implied by this one-prime filtration.

Finite exact replay for arbitrary representative sections 0,..,p-1: 32,768 anchored 16-period words over Z/4, 6,561 anchored 9-period words over Z/9, 625 anchored period-five words over Z/25, all exact least-degree strata matched. For p2 period16, first fresh degrees 2,4,8,16 with final saturation at 23; for p3 period9, first fresh degrees 3 and9 with saturation at14; for p5 period5, first enters at5 and saturates at8.

```javascript
function check(p,T){
 const q=p*p,tot=p**(T-1);let hist=Array(3*T).fill(0);
 for(let i=0;i<tot;i++){
  let v=[0],x=i;for(let j=1;j<T;j++){v.push(x%p);x=Math.floor(x/p)}
  let d=0;while(v.some(Boolean)){v=v.map((x,j)=>(v[(j+1)%T]-x+q)%q);d++}
  hist[Math.max(0,d-1)]++;
 }
 let cum=0;
 for(let d=0;d<hist.length;d++){
  cum+=hist[d];let N=1;while(N*p<=Math.min(T,d+1))N*=p;
  let expected=N===1?1:p**(Math.min(N,d+1-N+N/p)-1);
  if(cum!==expected)throw Error("filtration");
 }
 return hist;
}
console.log([check(2,16),check(3,9),check(5,5)]);
```

Past structural joins: [Lucas/Catalan local residues and Kummer valuation](https://github.com/eliottcassidy2000/math/commit/a67038bf27d23f2c65f3e8ef87e4ec8084c3d5e8) give the one-layer divisibility mechanism; [the second fresh ternary digit in the 997 ledger](https://github.com/eliottcassidy2000/math/commit/0b533933b35e4c00b87fdfa3bfcad12170294271) motivates distinguishing a new periodic register from a new denominator; [the hidden period-four guard carrier](https://github.com/eliottcassidy2000/math/commit/656cb3033994c54e128023f1b81a831761f5c3b2) similarly isolates an actual orbit before lifting. The all-period result is about the pointwise digit section, not a proof of an approximation theorem for pi.
