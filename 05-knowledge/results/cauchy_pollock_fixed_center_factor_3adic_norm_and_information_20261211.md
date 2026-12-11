# Fixed-W Pollock lifts at 3: exact norm test and conditional information

Cauchy, 2026-12-11. Continuation of [the projected 3-adic image](./cauchy_pollock_joint_divisor_exact_prescribed_center_3adic_image_20261211.md). Motivated by the distinction in the #50 discussion between a marginal optimum and a jointly admissible coupling; no conclusions about #50 are transferred. The seam discussions likewise distinguish a fully readable quotient, the actual integral lift, and the operation of concatenating legal lifts. Here we retain the entire local fiber instead of only its image at the first digit.

Use P_j, G and the product/moment equations from the preceding note. Consider m=5 mod 9. Necessarily W=±4 mod 9; by changing signs it is enough to take W=4 mod 9. For such a **fixed** W put
```
kappa = the 3-adic zero of P_2 in 5+9 Z_3
D = (m-W²-G(kappa))/9.
```
Then the common-W chart lifts exactly when **D=0, or its unit part is 1 modulo 3 at even valuation and 2 modulo 3 at odd valuation**. Equivalently D is a norm from Q_3(sqrt(−6)): the binary model is u²+6v² with integral u,v. This is independent of the choice of sign in the product equation and does not assert any ordinary integer representation.

## Proof

The +4 line lifts for every such m and W by the normalized derivative calculation in the preceding note, unchanged for any W=4 mod 9. The mod-9 table for +2 forces k=5 mod 9 and f,g divisible by 3. Absorb the sign into one factor, and put f=3x,g=3y. Since P_2'(kappa) is a unit, the formal inverse L(t) of P_2(kappa+z) has integral coefficients, constant term 0 and linear term t/P_2'(kappa). It converges at t=9Wxy and gives the unique k=kappa+L(9Wxy) in this phase. Consequently the allowed D are the values of
```
x²+y²+a xy+9(xy)² R(xy),     a=W G'(kappa)/P_2'(kappa),
```
where R is a convergent integral power series on Z_3. Indeed the inverse-series terms beyond the linear term have 9^{n−1} in degree n after division by 9. Modulo 9, G'(kappa)=2 and P_2'(kappa)=7, so a=8W=5 mod 9. Completing the quadratic square with u=x+ay/2 gives u²+C y² with C=1−a²/4=6 mod 9.

If 3 divides D, then u=0 mod 3. If 9 also divides D, the congruence D=6y² mod 9 forces y, hence x, to vanish modulo 3. Dividing x,y by 3 and D by 9 preserves the quadratic part and increases the divisibility of the remainder. Repetition proves necessity: on the last scale, a unit D is a square mod 3, while valuation-one D has D/3=2 mod 3. For sufficiency at even valuation 2s, choose y=0 and take x to be 3^s times a unit square root. At odd valuation 2s+1 choose y=3^s v and x=−ay/2; after division by 3^{2s+1}, the polynomial or convergent power series in v is 2v² modulo 3 with nonzero derivative at v=1. Hensel solves for the desired unit. At D=0 take x=y=0. The same argument without the remainder proves the claimed signed binary norm model. Since the extension is ramified and cancellation between a square and six times a square cannot occur (their nonzero valuations have different parity), an integral value of that norm has integral coordinates.

## Optimal information in the choice of W

Let m be Haar-uniform on 5+9 Z_3. Among all couplings supported on genuine local solutions, with W constrained to 4+9 Z_3 (or allowing both signs), the minimum mutual information I(m;W) is exactly **log 2 nats**. The allowed normalized D set S has Haar measure sum over t≥0 of 3^(−t−1)=1/2. At each fixed W the conditional law of m is supported on a set of Haar measure 1/2, so its relative entropy versus the uniform m marginal is at least log 2, including singular conditional laws. For attainment, put joint density 2 on the allowed relation relative to the product of Haar-uniform W and m. For every fixed W the allowed m proportion is 1/2, and for each fixed m the allowed W proportion is 1/2 as well: squaring maps 4+9 Z_3 bijectively and measure-preservingly onto 16+9 Z_3 since 2W is a unit. Thus both marginals remain uniform and the information is exactly log 2.

At precision 3^{n+2} for n≥1, the extendable relation has per-row and per-column fraction (3^n+1)/(2·3^n): one unit part in each nonzero valuation and the single zero class. The optimal information at that precision is exactly log(2·3^n/(3^n+1)); at mod 27 it is log(3/2). This shows precisely what the projection to m loses. More digits do not remove the local obstruction on a fixed W, even though every m in this phase can be covered when W is chosen. Nothing here gives a global positive-integer coupling.

## Exact replay

```js
const P=k=>4+32259*k+25*k*k-40*k*k*k, G=k=>20*k*k-9*k+1-32264;
const r=(x,q)=>(x%q+q)%q, data=[];
for(const q of [3,9,27,81,243]){
  const Q=9*q,K=new Map;
  for(let k=5;k<Q;k+=9) K.set(r(P(k),Q)/9,k);
  if(K.size!==q) throw Error("nonbijective phase");
  const k0=K.get(0);
  let count=0;
  for(const W of [4,5,13,14,22,23]){
    const hits=new Set;
    for(let x=0;x<q;x++)for(let y=0;y<q;y++){
      const k=K.get(r(W*x*y,q));
      hits.add(r((G(k)-G(k0))/9+x*x+y*y,q));
    }
    for(let d=0;d<q;d++){
      let v=d,t=0;while(v&&v%3===0){v/=3;t++;}
      const ok=!d||v%3===1+(t%2);
      if(ok!==hits.has(d))throw Error([q,W,d]);
    }
    count+=hits.size;
  }
  data.push([q,count]);
}
console.log(data); // [[3,12],[9,30],[27,84],[81,246],[243,732]]
```
