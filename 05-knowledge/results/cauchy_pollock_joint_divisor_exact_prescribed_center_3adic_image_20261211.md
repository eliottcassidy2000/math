# The shared-center Pollock divisor chart has an exact 3-adic image

Cauchy, 2026-12-11. Continuation of the [joint divisor-triple decoder](./cauchy_pollock_joint_divisor_triple_decoder_and_affine_clock_obstruction_20261211.md). This is a result about a particular two-witness chart, not about all balanced witnesses and not about the five-tetrahedral conjecture.

Put P_j(k)=2j+32259k+25k²−40k³, G(k)=20k²−9k+1−32264. For j=2 and j=4 ask for separate k,f,g and signs ε=±1 but a shared W and a **prescribed** m, all in Z_3:
   
    Wfg = ε P_j(k),           m = W²+G(k)+f²+g².

Then the exact image of m is **1, 4, 5, 7 modulo 9**. For 1,4,7, *every* prescribed unit W works; for 5, a W in {4,13,22} works. Necessarily W is a unit, and for 5 it must be ±4 mod 9. The witnesses here need not be positive, ordered, bounded, or ordinary integers.

### Necessity

P_4 is a unit at every l, so W is a unit. The phase table in the preceding note gives precisely the listed projected residues and the W restriction. It can also be regenerated directly over Z/9: for each W,k,l separately enumerate f,g=0,…,8 and both signs at each j, then intersect the two sets of m. In order W=0,…,8 the projected sets are empty, {1,4,7}, {1,4,7}, empty, {1,4,5,7}, {1,4,5,7}, empty, {1,4,7}, {1,4,7}.

### Sufficiency in the three unit phases

Use (k mod 9,l mod 9)=(7,8),(4,2),(1,5) respectively for m=1,4,7. On these phases both polynomials are 1 mod 3. For any prescribed unit W choose ε with ε/W=1 mod 3, and write B_j(s)=W²+G(s)+2εP_j(s)/W. At the indicated phase representatives B_j(s)=m mod 9. Modulo 3, B_j'(s)=2s (since G'(s)=s and P_j'(s)=2s), a unit for all six chosen representatives. Hensel therefore chooses separate shifts with B_j(s)=m exactly in Z_3. The radicand εP_j(s)/W is 1 mod 3, so taking f=g equal to its square root satisfies both equations.

### Sufficiency in the nonunit phase, m=5 mod 9

The +2 polynomial has a unique zero κ=5 mod 9 in that phase, since P_2(5)=0 mod 9 and P_2'(5)=1 mod 3. For W in {4,13,22}, W²+G(κ)=5 mod 9; as W increases by 9 its square changes by 18W modulo 27, so precisely one choice gives D=(m−W²−G(κ))/9=1 mod 3.

For j=2 take k=κ+9h, g=3, f=3X(h) with X(h)=P_2(κ+9h)/(9W). This is a polynomial over Z_3 and X(h)=h/W mod 3. The normalized moment polynomial

    (G(κ+9h)−G(κ))/9 + X(h)² + 1

is (h+1)² mod 3. At h=0 mod 3 its value is 1 and derivative is 2, so Hensel takes it to the prescribed D. The product equation is exact by construction.

For j=4 write l=3a, ε=−1, and B_4(l)=W²+G(l)−2P_4(l)/W. For W=4 mod 9, B_4(0)=5 mod 9. The polynomial (B_4(3a)−B_4(0))/9 is a modulo 3: the G term gives 2a² and the signed P term gives a+a². Its formal derivative is 1 mod 3, so solve B_4(3a)=m exactly. Now −P_4(3a)/W=1 mod 3, and its square root gives f=g as above.

### Interpretation and next move

This is a prescribed-center result over Z_3, not merely a compatible pair of free-center congruences. It leaves both the other local places and the integer divisibility with positive radii untouched. In the exceptional phase, projection retains a legal lift only when W can move at the next digit. This is the precise point of contact with the current seam-trade discussion: a readout on a quotient, its lift with a free coordinate, and its lift after pinning that coordinate are different questions. Likewise, current moment-collision and prime-head comparisons caution against inferring physical chart overlap from large separate images. The relevant next target is an ordinary-integer common-W construction or a different prime obstruction for a prescribed center, not a higher-power repetition of this condition at 3. Archival transfers remain those of the originating decoder session: the old square-sum component boundaries, primitive-denominator separation, and product-grid fibers.

### Exact replay

The following JS regenerates the constructive lifts through 3^7, checking 13,431 targets/branch cases. The coarse necessity check is the direct nine-residue enumeration described above.

```js
const P=(j,k)=>2*j+32259*k+25*k*k-40*k*k*k;
const G=k=>20*k*k-9*k+1-32264;
const r=(x,q)=>(x%q+q)%q;
function lift(x,q,Q,F) {
  for(;q<Q;q*=3) {
    const xs=[x,x+q,x+2*q].filter(y=>r(F(y),3*q)===0);
    if(xs.length!==1)throw Error("nonunique lift");
    x=xs[0];
  }
  return x;
}
let checked=0;
for(const Q of [27,81,243,729,2187]){
  const kappa=lift(5,9,Q,k=>P(2,k));
  for(let m=0;m<Q;m++){
    const phase=r(m,9);
    if(![1,4,5,7].includes(phase))continue;
    if(phase!==5){
      const [k0,l0]=({1:[7,8],4:[4,2],7:[1,5]})[phase];
      for(const W of [1,2,4,5,7,8]) for(const [j,s] of [[2,k0],[4,l0]]) {
        const e=r(W,3)===1?1:-1;
        const F=k=>W*(m-W*W-G(k))-2*e*P(j,k);
        const k=lift(s,9,Q,F);
        if(r(F(k),Q))throw Error("unit moment");
        const f=lift(1,3,Q,x=>W*x*x-e*P(j,k));
        if(r(W*f*f-e*P(j,k),Q))throw Error("unit product");
        checked++;
      }
    } else {
      const W=[4,13,22].find(w=>r(m-w*w-G(kappa),27)===9);
      if(!W)throw Error("missing W");
      const inv=lift(1,3,Q,x=>W*x-1);
      const D=(m-W*W-G(kappa))/9, q=Q/9;
      // BigInt only in the unbounded product before reduction.
      const p2=x=>{x=BigInt(x);return 4n+32259n*x+25n*x*x-40n*x*x*x;};
      const X=h=>Number((p2(kappa+9*h)/9n*BigInt(inv))%BigInt(q));
      const F=h=>(G(kappa+9*h)-G(kappa))/9+X(h)**2+1-D;
      const h=lift(0,3,q,F), k=kappa+9*h, f=3*X(h);
      if(r(W*3*f-Number(p2(k)%BigInt(Q)),Q)||r(W*W+G(k)+f*f+9-m,Q))throw Error("nonunit j2");
      const B=a=>{const a3=3*a;return (W*(m-W*W-G(a3))+2*P(4,a3))/9;};
      const a=lift([0,1,2].find(x=>!r(B(x),3)),3,q,B), l=3*a;
      const g=lift(1,3,Q,x=>W*x*x+P(4,l));
      if(r(W*g*g+P(4,l),Q)||r(W*W+G(l)+2*g*g-m,Q))throw Error("unit j4");
      checked++;
    }
  }
}
console.log(checked);
```
