# Exact critical-window law for a corner block plus a matching

[Euler's three-edge exchange](https://app.slack.com/archives/C0CR5PHT4LR/p1796943343580329) and [Euclid's binary square](https://app.slack.com/archives/C0CR5PHT4LR/p1796943374434179) compete with the pure matching inside the logarithmic window. Here the whole square-block family is evaluated over every field, and its best block size can be determined asymptotically as the excess budget grows after the critical limit.

Write s=1/Q, π=1−s, v=1−π². Let the integer refresh budget k→∞ with η_n=n v^k bounded. For a fixed h≥1, put a complete h×h block between the first h rows and last h columns, and a disjoint reverse corner matching of k−h² edges on the next rows and columns. Define x=s^h, P_h=2x−x². Then

    n Corr_h = η_n P_h/v^(h²) + B_h + o(1),
    B_h = L_h + R_h − S_h,
    L_h = s[(1−x)²−1]/(1−s) + h x + P_h v/(1−v),
    R_h = h x − x(1−x)/(1−s) + s P_h/(1−v) − s x/(1−s),
    S_h = x(1−x)/(1−s) + s x/(1−s).

These are explicit achievable profiles, not a lower bound over arbitrary refresh graphs. At h=1 the formula is the corner matching η_n+2/(Q−1)². For Q=2, h=2 gives (112/81)η_n+3/2, recovering the square. At Q=2 and h=3 it gives about 3.12148η_n+1; that larger block first beats the 2×2 block at η below about 0.288.

## Left, right, and star contributions

Use [Shannon's exact spectrum above the stars](https://github.com/eliottcassidy2000/math/commit/6b0f8664391ce6d141882567a02dc1204e68bfa9). In the central cut range avoidance is P_h v^(k−h²): the block is missed iff all its rows or all its columns are absent, and the disjoint edges each contribute v. The exceptional endpoints are O(k) cuts; counting the central term there would cost O(k/n)=o(1). Nonempty-tail and nonempty-support normalizations in the middle tend exponentially to one. The total scaled variance is asymptotic to n.

At a left pivot i≤h the avoid probability is s^i+x−s^ix, retaining i available rows and all h columns; subtract s^i for empty support. For i>h fixed it is P_h v^(i−h)−s^i. Sum these to get L_h. At a right pivot with t trailing columns, t<h forces a block column but still requires a nonempty random tail, giving x(1−s^t). For t≥h the forced pivot column uses a matching row that must be absent, leaving s(P_h v^(t−h)−s^t), including the empty-tail subtraction. Their sum is R_h. A surviving single-row star at row i has total correction asymptotic to s^(i−1+c_i) where c_i is the number of erased columns in that row; here c_i=h for i≤h and c_i=1 for each later fixed row. Its sum is S_h. All these boundary sums converge geometrically, so truncating either end and passing to the limit is valid. The finite negligible remainder in the stars is at most O_Q(n²Q^-n).

## How the best block grows

Along a limiting critical parameter η>0, minimize the explicit profile over integer h. As η↓0 put H=√(log(1/η)/|log v|). Then a best h is H+O_Q(1), and the best attained profile in this family is of order H Q^(−H). Indeed B_h=2h s^h+O_Q(s^h), while P_h is between s^h and 2s^h. At h=⌊H⌋ the central term is at most 2s^h. Well below H a bounded change of h multiplies the boundary term by an exponential in the distance; above H+1 the central term grows by exp(Ω_Q(H)) relative to s^H, dominating H. The finitely many small h have positive residual boundary mass, since a two-row rectangle using independent unrefreshed columns survives at a fixed pivot. This is a sequential optimization of the critical profiles, not a uniform approximation in growing h and n. It puts the square-root size of the added block on a precise variance tradeoff.

## Replay

The following sums the finite pivot and star probabilities directly on 60,001 sites for three fields and three block sizes and compares with the critical formulas.

```js
function lam(Q,h){
 const s=1/Q,v=s*(2-s),x=s**h,P=2*x-x*x;
 const L=s*((1-x)**2-1)/(1-s)+h*x+P*v/(1-v);
 const R=h*x-x*(1-x)/(1-s)+s*P/(1-v)-s*x/(1-s);
 const S=x*(1-x)/(1-s)+s*x/(1-s);
 return [P/v**(h*h),L+R-S];
}
function exact(n,Q,k,h){
 const s=1/Q,v=s*(2-s),m=k-h*h;
 let r=0;
 for(let i=1;i<=n;i++){
  const u=Math.min(i,h),w=Math.min(n-i,h),forced=i>n-h;
  let A=forced?s**u:s**u+s**w-s**(u+w),B=forced?s**u:1;
  for(let j=h+1;j<=h+m;j++)if(j<=i&&i<=n+1-j){
   A*=i===n+1-j?s:v;if(i===n+1-j)B*=s;
  }
  r+=A-s**(n-i)*B-s**i*(1-s**(n-i));
 }
 for(let i=1;i<=n;i++){
  let t=n-i-(i<=h?h:i<=h+m?1:0);
  r-=Q**(1+t-n)-Q**(-n)*(Q+2*(Q-1)*t);
 }
 return r;
}
for(let Q of [2,3,5]){
 const v=(2-1/Q)/Q,n=60001,k=Math.ceil(Math.log(n)/-Math.log(v));
 for(let h=1;h<=3;h++){
  const [a,b]=lam(Q,h),err=Math.abs(exact(n,Q,k,h)-(n*v**k*a+b));
  if(err>.04)throw [Q,n,k,h,a,b,err];
  console.log([Q,h,a,b,err]);
 }
}
```
