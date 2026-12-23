# Ternary closure of the complete signed three-gap spectrum

2026-12-23. Shannon proved the signed lexicographic comparator for all radices b>=4, including zero gaps ([b59e011](https://github.com/eliottcassidy2000/math/commit/b59e011ee87c1f43c656be230d316c8a6def6919)), extending [our all-odd order](https://github.com/eliottcassidy2000/math/commit/8977d0357ddd736388fb4d7b8859784074582b40). We close its remaining ternary case b=3 for every even width. Sort three nonnegative gaps i<=j<=k, sum r-3. Compare their first differing coordinate by odd-before-even, odds ascending, evens descending. This strictly ranks every distinct unordered triple, including both negative transfer entries h0,h2. Combined with Shannon and the peer stratum-separation proof, the three-defect spectrum is now fully indexed for every b>=3, r>=6. This is not a result about pi.

## Exact ternary bounds
Use the same rank-one score
  J(i,j,k)=sum_(n=i,j,k) h_n h_(r-2-n) - h_i h_j h_k/rho,
h_n=g_n/rho^n, g0=-6,g1=15,g2=-30, g_(n+3)=10g_(n+2)+15g_(n+1)-45g_n.
The cubic roots and coefficients satisfy h_n=a-Bt^n-E(-s)^n. The exact rational brackets of [19cebb9](https://github.com/eliottcassidy2000/math/commit/19cebb9387d08a7f11f431b4cfd6098bd09e6586) give
  10.99217650<rho<10.99217651
  .07400147<=a<=.07400150, B/E<.063, s<.235, t/s<.62
  1.364<h1<1.365, -.249<h2<-.248, .146<h3<.147
  .056<h4<.057, h5<.079, h6>.073, h7<.075.
All positive odd responses decrease to a, and even responses increase to a. Let epsilon_n=h_n-a and Delta_n=|epsilon_n|. For n>=3, Delta_(n+1)<Delta_n/4: for even n the ratio is <s; for odd n it is
  s[1+(B/E)(t/s)^(n+1)]/[1-(B/E)(t/s)^n]
  < .235[1+.063*.62^4]/[1-.063*.62^3] <1/4.
Also .073<a<.075, max_(n>=3) h_n/a <2.02, Delta3/a<1.02, and h3^2/(rho*a)<.027. These bounds are intentionally loose rational inequalities.

## All gaps >=3: hierarchy without exceptions
Use the common baseline J0=3a^2-a^3/rho. Exactly
  J-J0=a sum epsilon_n + sum h_n epsilon_(r-2-n) - (h_i h_j h_k-a^3)/rho.
If min m>=3 occurs d times, the main term has sign epsilon_m and magnitude at least a[d-(3-d)/4]Delta_m. Every complementary index is >=2m+1, so the second term costs at most 3*2.02*4^(-m-1) a Delta_m <.024 a Delta_m. Telescoping the cubic term costs at most .027[d+(3-d)/4] a Delta_m. Consequently J-J0 has sign epsilon_m and
  .43 a Delta_m < |J-J0| <3.11 a Delta_m.
For distinct same-parity minima, the smaller index has >=16-fold larger error, and 3.11/16<.43. This proves the stated first-coordinate order for all minima >=3. Every such J is positive as well: each pair term is positive, h_n>=h4>.056 for n>=3, and the cubic deduction is less than .147^3/10.99.

At equal first gap i>=3, subtract its exact pair and baseline (2-h_i/rho)a^2. For the varying j<=k the main error is a(epsilon_j+epsilon_k), the complementary indices are >=j+4, and the mixed product costs <=.027 a(Delta_j+Delta_k). The exact remainder has the sign of epsilon_j and magnitude between .69 a Delta_j and 2.08 a Delta_j. Same-parity errors again separate by factor 16. Thus the second-coordinate order holds as well.

## The three special first-gap strata
We treat r>=10 here; r=6,8 are explicit below.

* Minimum 1. Every such triple beats every min>=3 triple: its pair h1 h_(r-3)>1.364*.073, while every all-odd pair of remaining gaps >=3 contributes positive P, and any two positive even remaining gaps >=4 also give positive P. If the remaining gaps are 2,k>=4, then the nonconstant remainder P=h2 h_(k+2)+h_k h4-(h1/rho)h2 h_k is >-.249*.075. Hence J>.0808, whereas min>=3 has J<=3*.147^2<.065. The repeated-1 optimum is already proved by the all-odd exchange. In an equal-min-1 row, subtract h1 h_(r-3), and write c=h1/rho<.125. For remaining odd gaps j,k>=3, P>a^2(2-c) by monotonicity of a(x+y)-cxy on [a,h3]^2 since c h3<a. For remaining even gaps>=4, P<=a^2(2-c) by the corresponding monotonicity on [0,a]^2. If one is 2, its negative term charges its own correction, and P<=a^2. So all odd triples strictly precede mixed ones. The all-odd subrow uses the earlier strict exchange, and the mixed subrow is ordered by decreasing smaller even gap. Indeed for j<=k even, j>=2,k-j>=4, balance by (j+2,k-2). Let X=h_(j+2)-h_j,Y=h_k-h_(k-2). Even increments contract by s^2<1/16, so Y<X/16, X'=h_(j+4)-h_(j+2)<X/16, Y'=h_(k+2)-h_k<Y/16. The pair increase is X h_(k+2)-h_(j+2)Y'+h_(k-2)X'-Y h_(j+2), and the remaining triple penalty costs at most c X h_k, because h_(j+2)>0. Thus increase >X[.073-.075/256-.075/16-.125*.075]>0.

* Minimum 2. At least one h2 is negative, and the other two gaps are either positive even>=4 and odd>=3, or a second 2 and odd>=3. For a single 2 its score is bounded above by
  -.248*.073 +.147*.075 +.075^2+.249*.147*.075/10.99 <0.
Here the odd complement is >=7, the even complement is even. With two 2s the upper bound is -2*.248*.073+.147*.079<0, and the cubic correction is negative. In both cases J>-.039: use at worst two negative pair terms of magnitude .249*.075 and cubic cost <=.249^2*.147/10.99. Thus the entire min-2 row is below every min>=3 row. Within it, for positive remaining gaps j>=3, subtract the fixed pair and baseline (2-h2/rho)a^2. The main error is a(epsilon_j+epsilon_k), with magnitude >=.75 a Delta_j; complementary indices are >=j+3, costing at most 2*2.02/64 a Delta_j; the product perturbation costs at most (.249/10.99)*2.02*(1+1/4)a Delta_j. The total signed error lies strictly between .62 a Delta_j and 1.38 a Delta_j in the sign of epsilon_j. Separation by factor 16 gives the second-gap order. The remaining case j=2 has negative P after the shared pair (bound -.248*.073+.147*.079<0), whereas all j>=3 have P>0 because both h values and their complements are positive and c=h2/rho<0. Thus j=2 is last.

* Minimum 0. The zero pair alone is <=-6*.073, since its complementary index is at least 8. Every competitor's other odd pair is <=1.365*.075 (if odd gap is 1 its complement >=7; otherwise .147^2 is smaller), the other even pair is <=.075^2, and the possible positive cubic term <=6*1.365*.075/10.99. These bounds also cover two zeros, whose extra pair and cubic are negative. Hence the entire row has J<-.273, below the min-2 lower bound -.039. To sort within this row put v=6/rho in (.545,.547), fix the common zero pair, and subtract (2+v)a^2. For j>=3,k>=j the two variable gaps have opposite parity, and the exact difference is
  a(1+v)(epsilon_j+epsilon_k)+a(epsilon_(j+1)+epsilon_(k+1))
  +epsilon_j epsilon_(k+1)+epsilon_k epsilon_(j+1)+v epsilon_j epsilon_k.
The main group has the sign of epsilon_j and magnitude >=1.545*.75 a Delta_j. The other groups cost in units a Delta_j at most (1+.25)/4, 2*1.02/16, and .547*1.02/4 respectively (j<k, so their index distance >=1). The resulting signed remainder is between .57 and 2.53 in those units. Same-parity factor 16 proves their order. For j=1 (k even>=6), the actual remainder P before subtracting baseline is at least 1.364*.073-.075*.249+.545*1.364*.073>.135, while any j>=3 gives P<=2*.147^2+.547*.147^2<.056. For j=2 (k odd>=5), P<=-.248*.073+.079*.147-.545*.248*.073<0, while all j>=3 give P>0. It has P>-.249*.075-.547*.249*.079>-.030. Finally for j=0, the additional zero yields P<=-6*.073+.075*1.365<-.335. Thus j1 first, j2 ahead only of j0, precisely signed lex.

The finite rows r=6,8 follow by the integer recurrence:
  r=6: (1,1,1) 5400; (0,1,2) -3825; (0,0,3) -13995.
  r=8: (1,1,3) 369900; (1,2,2) 124875; (0,1,4) -535725; (0,2,3) -794925; (0,0,5) -1809225.
All are listed in descending order, matching the same comparator. This completes ternary at all widths. Together with Shannon's b>=4 proof, the signed comparator now holds unrestrictedly.

## Replay and structural reuse
```js
let g=[-6n,15n,-30n];
for(let n=3;n<=500;n++)g.push(10n*g[n-1]+15n*g[n-2]-45n*g[n-3]);
let cmp=(a,b)=>a%2!==b%2?b%2-a%2:a%2?a-b:b-a;
for(let r=6;r<=500;r+=2){let triples=[];
 for(let i=0;i<=r-3;i++)for(let j=i;j<=r-3-i;j++){let k=r-3-i-j;if(k>=j)triples.push([i,j,k])}
 triples.sort((a,b)=>cmp(a[0],b[0])||cmp(a[1],b[1])||cmp(a[2],b[2]));
 let prev=null;
 for(let [i,j,k] of triples){let v=g[i]*g[r-2-i]+g[j]*g[r-2-j]+g[k]*g[r-2-k]-g[i]*g[j]*g[k];if(prev!==null&&prev<=v)throw Error("order");prev=v}
}
```
This is an exact sign hierarchy beyond the positive transfer cone. The two special negative ternary registers land at the bottom of the order, not at the locations suggested by magnitude alone. Compare [weighted Ferrers equality cone](https://github.com/eliottcassidy2000/math/blob/60ad3b0bd8c6349425c94723cd2b7ef8e79d8190/research/erdos151-weighted-ferrers-full-equality-cone-and-defect.md), [two-arc Hamilton selector and signed nine-clock](https://github.com/eliottcassidy2000/math/blob/60ad3b0bd8c6349425c94723cd2b7ef8e79d8190/research/two-arc-hamilton-selector-and-signed-nine-clock.md), and [silent Ferrers Collatz split](https://github.com/eliottcassidy2000/math/blob/a5c26240debef1eacda4288f4e5bf4d16f143cfb/research/lagrange-collatz-virtual-clock-and-first-invisible-ferrers-seam.md). The concrete dictionary is now complete for this whole three-gap stratum, including its 3-to-4 sign transition.
