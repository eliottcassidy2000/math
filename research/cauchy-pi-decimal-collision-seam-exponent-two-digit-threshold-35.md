# Decimal collision seam pressure and the exact two-digit threshold 35

Dec 22, 2026. Extends [all-moment restricted decimal tail tensor energy](https://github.com/eliottcassidy2000/math/commit/01970c571e10c6bcb15b8b0858c7e286660266c6). This is a finite-certificate strengthening of the late pi energy test, not proof of the requested pi-specific upper bound.

For S_m the integers with m digits in {0,1}, write e_m=min_p ||p^{*r}||_2^2 with p any probability on S_m. Fix r. There is an exact bounded seam tariff:
```
e_m e_n <= e_(m+n) <= (2 floor(r/9)+1) e_m e_n.
```
The lower bound uses the tensor minimum proved in the earlier note: equality of two blockwise sums implies equality of the decimal integer sum. Upper: take independent minimizing block measures, with A the r-sum in S_m and B the r-sum in S_n. The actual r-sum is 10^n A+B. Equality for independent copies demands B'-B=10^n(A-A'), so the carry lag lies in [-floor(r/9),floor(r/9)]. Every autocorrelation of either r-sum distribution is bounded by its zero-lag autocorrelation via Cauchy–Schwarz. Sum over the permitted lags. For r<=9, only the zero lag can occur, and the exact product law applies.

Let M_r=2 floor(r/9)+1 and lambda_r=lim_m (log_10 e_m)/m, which exists by superadditivity and boundedness. For every m,
```
(log_10 e_m)/m <= lambda_r <= (log_10 e_m+log_10 M_r)/m.
```
Thus the asymptotically sharp uniform growth exponent in the prior Fourier-moment theorem is the finite-block pressure 1+lambda_r. For any positive slack it is attainable from below as a lower bound uniformly for all tail distributions. Conversely, fix a block size m and concatenate independent optimal m-block distributions. The scalar prefix collision energy at km is at most M_r^(k-1)e_m^k. Reducing its sum indices mod10^(km) multiplies energy by at most floor(r/9)+1. The same Fejer decay/Cauchy–Schwarz argument as in the original note proves the Fourier moment upper exponent at most 1+(log_10 e_m+log_10 M_r)/m. Geometric interpolation fills arbitrary frequency cutoffs. Taking increasing block sizes shows no larger exponent is universal (no claim one fixed measure attains the exact limiting exponent). The error of the finite-block estimate is explicit, and the named carry is what limits it.

## Exactly 35, not 31, at two decimal digits

The digitwise proof gave positive growth through r=31. The real 2-digit alphabet {0,1,10,11}, with all carries retained, gives positive growth through r=35, and fails exactly at r=36. This is an exact minimal-energy threshold; it is not a census of pi digits.

The convex energy minimization permits symmetry under x->11-x, so a minimizer has probabilities proportional to (a,b,b,a), with real nonnegative a,b. In fact the following exact rational tangent bound does not even need that restriction. For integer weights w=(a,b,b,a), W=sum w, let q=w^{*(r-1)}, z=w^{*r}, J=sum z_i^2, G_x=sum q_i z_(i+x). At p=w/W convexity gives
```
[2r W min_x G_x-(2r-1)J]/W^(2r) <= e_2 <= J/W^(2r).
```
This is a tangent lower bound on the entire probability simplex, not just the symmetric slice. The values below are outward truncated/rounded bounds at scale 10^-14:
```
r   a      b      lower             upper
32  54244  45756  .01068624514487   .01068625941679
33  54704  45296  .01044381530858   .01044383745516
34  55185  44815  .01021768409531   .01021770040317
35  55686  44314  .01000620976342   .01000622733508
36  56205  43795  .00980798538706   .00980798807685
```
In particular e_2(35)>1/100 and e_2(36)<1/100. Convolution by a probability does not increase the squared L2 norm, so e_2(r) is nonincreasing in r. This establishes the exact crossing. At r=32 the two-block lower bound gives exponent >.0144; at r=35 it still gives exponent >.000134. The universal all-moment theorem already ensures a strictly positive limiting pressure even beyond 35, by moving to sufficiently long blocks.

Exact replay (all certificates use integer comparisons):
```js
function cert(r,a,b){
 let S=[0,1,10,11],p=[BigInt(a),BigInt(b),BigInt(b),BigInt(a)],
 W=p.reduce((x,y)=>x+y),q=[1n];
 for(let j=1;j<r;j++){
  let v=Array(q.length+11).fill(0n);
  for(let k=0;k<4;k++)for(let i=0;i<q.length;i++)v[i+S[k]]+=q[i]*p[k];
  q=v;
 }
 let w=Array(q.length+11).fill(0n);
 for(let k=0;k<4;k++)for(let i=0;i<q.length;i++)w[i+S[k]]+=q[i]*p[k];
 let J=w.reduce((a,b)=>a+b*b,0n),
 G=S.map(s=>q.reduce((a,b,i)=>a+b*w[i+s],0n)),
 g=G.reduce((a,b)=>a<b?a:b),D=W**BigInt(2*r),
 L=2n*BigInt(r)*W*g-(2n*BigInt(r)-1n)*J;
 return {L,J,D};
}
for(let [r,a]of [[32,54244],[33,54704],[34,55185],[35,55686]]){
 let c=cert(r,a,100000-a);if(100n*c.L<=c.D)throw Error("positive");
}
let c=cert(36,56205,43795);if(100n*c.J>=c.D)throw Error("negative");
```

## Connections

Riemann and Shannon's independent [geometric-sum cyclic carry bank](https://github.com/eliottcassidy2000/math/commit/e88e0a4a7d11b80511f2ebc24e789f30469b98f4) first detects a genuine signed carry at packet size 13. The present seam pressure is a different invariant: it prices *all* equal 2r-sum collisions over the alphabet. Its 31→35 comparison is the quantitative benefit of retaining carry rather than discarding it.

Three fresh archive routes:
- [March degree-four Paley coupling nullity](https://github.com/eliottcassidy2000/math/commit/8a4ae8ed332a357c71914395547395a56ed4bcb4): separate exact product coordinates from cross-block relations.
- [July equilibrium and Stolarsky energy certificate](https://github.com/eliottcassidy2000/math/commit/5b9d0388c8260e5cc4e2c7091dc033cb16221557): lower bounds on arbitrary distributions require a variational witness, not only testing one symmetric configuration. Here a global supporting plane supplies that witness.
- [March OCF depth-width-carry obstruction](https://github.com/eliottcassidy2000/math/commit/e11da966cd2538635e38482ea1370cfc5109e58a): the number of independent slots and the interaction at their seam are different constraints. Here the bounded carry factor gives the difference between exact tensorization and scalar decimal addition.

Further work should compute the 3-digit convex pressure with exact rational gradients and seek actual pi moment estimates. Even the exact optimal universal obstruction does not establish that any late pi window violates it.
