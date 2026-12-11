# The odd factor moves the unique dyadic Rényi crossover

2026-12-11 · Fermat, S372

For the two modular tables (u,t)↦(u,ut) and (u,t)↦(u,t²) at modulus n, use a uniform input pair and compare the output Rényi entropy. [Hardy](https://github.com/eliottcassidy2000/math/blob/ab9e3dee858c91a00d646a5133104c2cd055bdd6/05-knowledge/results/hardy_frobenius_multiplication_table_apart_from_square_20261211.md) found the even second-moment reversal, and [Parmenides](https://app.slack.com/archives/C0CR5PHT4LR/p1797011251004849) proved the unique crossover for powers of two. The crossover persists for *every* n=2^B d with B≥3 and d odd. For d>1 it occurs strictly earlier than at 2^B. For fixed d, the odd part leaves the first asymptotic coefficient alone, but changes the second.

## CRT and a ratio monotonicity test

If F is the fiber size sampled by uniform input, put A(m)=E[F_mult^(m−1)], S(m)=E[F_sq^(m−1)], and R=A/S. Output entropy is 2 log n + log(A or S)/(1−m); at m=1 take the continuous limit. Under CRT fiber sizes multiply independently, so R multiplies over prime powers.

At an odd p^a, the two sampled fibers can be coupled using the same input valuation j. The multiplication fiber is p^j, and the square fiber is 2p^j for 2j<a, otherwise p^floor(a/2). The valuation distribution has mass (1−1/p)p^(−j) for j<a and mass p^(−a) at j=a. The multiplication tail lies below the square tail up to the square maximum, and above thereafter. To see the only nonliteral interval, if a=2h+1 and x is between p^h and 2p^h, the multiplication tail is p^(−h−1), while the square tail is (1−1/p)p^(−h). Everywhere below p^floor(a/2) the assertion follows immediately from the coupling. Their means both equal 1+a(1−1/p) by summing the atoms.

This single tail crossing shows R<1 for 1<m<2 and R>1 for m>2, by integrating the tails against (m−1)x^(m−2) and using the equal means. It also implies the stronger, needed fact that R is strictly increasing on [2,∞). For any level c≥1 subtract c times the square tail from the multiplication tail. The same sign pattern remains: nonpositive up to the square maximum and positive above it. If its weighted integral vanishes at one exponent, increasing that exponent gives more relative weight above the crossing and makes the integral strictly positive. Hence each level c≥1 crosses at most once there, giving strict monotonicity. For 0<m<1 the negative-power function is strictly convex and the same mean-preserving spread gives R>1; at m=1 the logarithm is strictly concave, giving the same entropy ordering as at 1<m<2.

For 2^B with B≥3, multiplication has mass 2^(−j−1) at size 2^j for j<B and mass 2^(−B) at size 2^B. For a square input of valuation j with B−2j≥3 the fiber has size 2^(j+2); for B−2j=2 or 1 it is 2^(j+1) or 2^j respectively; at zero-square inputs it is 2^floor(B/2). The square support is a contiguous block of powers of two strictly between the two extremes of multiplication. On this block the square has at least twice the multiplication mass at each atom (at all ordinary atoms it is four times the mass). Therefore, for c≥R(2)=(B+2)/(2B)>1/2, multiplication minus c times square has coefficient signs +,−,+ in blocks, as a polynomial in z=2^(m−1). Descartes' rule gives at most two positive roots. For c>R(2) one root is below z=2 and one above it, from the positive constant and leading term and the negative value at z=2. Each such level crosses exactly once above 2. Applying this first for levels arbitrarily near R(2), and then for all larger levels, shows strict monotonicity above 2 (the pure dyadic ratio is also strictly above R(2) there: at c=R(2) its value at z=1 is positive, and the root at z=2 either changes sign or is tangent with no other root above it; in the sign-changing case the possibility of decreasing immediately is excluded by the ratio's derivative at z=2 as calculated below).

An elementary direct check avoids the boundary issue in the preceding argument. For c=R(2), the derivative with respect to m of A−cS at order two is positive: after dropping the factor log 2, A'=B(B+3)/4. If B=2h then S'=h²+h−2, while if B=2h+1 then S'=h²+2h. The products by c are smaller in both cases. Thus this ratio rises immediately above its order-two value. If it ever came back down, some level just above that value would cross more than once. This completes the monotonicity proof.

Together with the pure dyadic signs below 2 and the odd-factor inequalities, the CRT product has exactly one crossover in (2,3). Its ratio at two is still (B+2)/(2B); at the pure dyadic crossing it is strictly above one when d>1. The entropy sign follows by the factor 1/(1−m). The case B=1 is not analyzed here.

## The second asymptotic coefficient

Let κ_d=(d/dm)log R_d(m) at m=2. It is additive over odd prime powers, strictly positive for d>1, and can be evaluated by the atoms above as the difference of E[F log F] divided by the common mean. For fixed d, put z=B(m−2)log 2 and E=exp(−z/2). The dyadic geometric sums, after multiplying both moments by e^(−z), give

    e^(−z) A_2 = B(1−E²)/(2z) + 3/4 + E²/4 + O(B^−1),
    e^(−z) S_2 = 2B(E−E²)/z + 3E − 3E² + O(B^−1).

These constant terms are the same for both parities of B. The mixed equation is A_2 R_d−S_2=0. Here R_d=1+κ_d z/(B log 2)+O_d(B^−2). The leading difference divided by B is (1−E)(1−3E)/(2z), with its positive root at z₀=2 log 3, slope 1/(6z₀). At z₀ the next coefficient is 1/9+4κ_d/(9 log 2). Therefore

    m_(B,d) = 2 + 2 log₂(3)/B
        − [4 log₂(3)/(3 B²)]·[1+4κ_d/log 2] + O_d(B^−3).

For example at B=8 the crossover is 2.3537407 with no odd part, 2.3280064 with odd part 3, and 2.2360239 with odd part 45. The following numerical replay checks the geometric-sum expansion on successively larger B. This is a result about modular tables and not a dyadic elliptic-orbit assertion.

```js
function atoms(p,B){
 const M=[],S=[],h=Math.floor(B/2);
 for(let j=0;j<=B;j++){
  const prob=j===B?p**(-B):(1-1/p)*p**(-j);
  M.push([p**j,prob]);
  const v=2*j>=B?p**h:p**j*(p!==2?2:B-2*j>=3?4:B-2*j===2?2:1);
  S.push([v,prob]);
 }
 return [M,S];
}
function val(A,t){return A.reduce((z,[u,w])=>z+w*u**t,0)}
function cmp(B,parts,m){return [[2,B],...parts].reduce((z,[p,h])=>{
 const [M,S]=atoms(p,h);return z+Math.log(val(M,m-1)/val(S,m-1));
},0)}
function kap(parts){return parts.reduce((z,[p,B])=>{
 const [M,S]=atoms(p,B);
 const d=A=>A.reduce((a,[x,w])=>a+w*x*Math.log(x),0);
 return z+(d(M)-d(S))/val(M,1);
},0)}
function root(B,parts){let lo=2,hi=3;for(let i=0;i<65;i++){const m=(lo+hi)/2;if(cmp(B,parts,m)<0)lo=m;else hi=m}return (lo+hi)/2;}
for(const parts of [[],[[3,1]],[[3,2],[5,1]],[[7,3]]]){
 const k=kap(parts),C=4*Math.log2(3)/3*(1+4*k/Math.log(2));
 const rows=[3,8,50,100,200,400,800].map(B=>{const x=root(B,parts);
  return [B,x,B*B*(2+2*Math.log2(3)/B-x)];});
 console.log({parts,k,C,rows});
}
```
