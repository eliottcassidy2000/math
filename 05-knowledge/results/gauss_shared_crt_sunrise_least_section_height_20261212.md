# Least section heights on the positive CRT elliptic fiber

The [positive oval](https://github.com/eliottcassidy2000/math/commit/ece2d90e9d287bc32732966f63b1df5ae5b7fa2c) distinguishes real from rational feasibility, while the [torsion-parameter census](https://github.com/eliottcassidy2000/math/commit/fd5a9aabebbc96bdbe9b54e65dfe64bc793ac3d2) measures the input parameter. Here the output is the **least height of an actual positive section**. We give an exact height sequence near the balanced wall and a diverging height sequence near the smooth fiber k=11, simultaneously at the real place and any specified finite set of primes.

For a positive rational normalized triple, write it uniquely as (a,b,c)/(a+b+c) with primitive positive integers a,b,c. Its section height here is H=a+b+c, a projective height comparable to max(a,b,c). The reciprocal parameter is
```
           k=H(1/a+1/b+1/c).
```

## Sharp wall estimates, and examples of least height exactly 3m

For three distinct entries in increasing order, a≤H/3−1 and c≥H/3+1. Hence the triple majorizes (H/3−1,H/3,H/3+1): the biggest entry is at least as large and the smallest is at most as large. Strict convexity of 1/x then gives
```
             k−9 ≥ 54/(H²−9),
```
with equality exactly at a primitive consecutive triple. Equivalently, nonrepeating shape forces H≥3 sqrt(1+6/(k−9)). The gap can also be read as ∑_(i<j)(a_i−a_j)²/(a_i a_j), with the two constants 54 and 126 below coming from different integer spacing patterns.

For a fixed integer sum H and three distinct entries, simultaneously maximize the smallest entry and minimize the largest entry. This gives the following sharper exact minima of k−9, by the same convexity argument (the displayed optimizers are primitive):
```
 sum        closest distinct triple      k−9
 3m         (m−1,m,m+1)                  6/(m²−1)
 3m+1       (m−1,m,m+2)                  (14m−2)/[(m−1)m(m+2)]
 3m+2       (m−1,m+1,m+2)                (14m+16)/[(m−1)(m+1)(m+2)].
```
For the second and third rows, the bounds a≤m−1,c≥m+2 follow directly by rounding H/3±1 outward. By the torsion criterion, the same minima hold for *nontorsion* shapes where the listed triples exist, except at H=7, whose only distinct shape is (1,2,4) and is torsion. The first and third optimizers are never geometric progressions, and the second is geometric only at m=2. There are no nontorsion triples below H=6. The normalized penalty H²(k−9) tends to 54 in the first residue and 126 in the other two.

Take m positive and divisible by 3, and put k_m=9+6/(m²−1). Then v_3(k_m)=1 and v_3((k_m−1)(k_m−9))=1, so neither positive torsion locus is possible. In particular a positive section cannot have repeated coordinates. The sharp inequality forces H≥3m for every positive rational section of this fiber, and (m−1,m,m+1) attains it uniquely up to permutation. These examples have a precisely known global minimum, not just a sequence of points of increasing height.

## Divergence near a smooth fiber at all the prescribed places

Another family is
```
 (a,b,c)=(m+2,2m+3,3m+1),      H=6m+6,
 k_m = 11 − m(37m+59)/[(m+2)(2m+3)(3m+1)] .
```
For m>0 divisible by 210 the three coordinates are pairwise coprime: their pairwise common divisors divide 1,5,7 respectively, and none of the latter possible primes survives. Their gcds with H are 2,3,1 respectively, using H−6a=−6, H−3b=−3, H−2c=4. Also ab+bc+ca is coprime to abc because the coordinates are pairwise coprime. Thus the reduced denominator D_m of k_m is exactly abc/6.

For **any** positive rational section at parameter k, represented by primitive positive integers of sum h, the reduced denominator D of k divides their product, and AM–GM bounds that product by (h/3)³. Consequently
```
          3 D_m^(1/3) ≤ least section height at k_m ≤ 6m+6.
```
In particular the least height is Θ(m). The rational parameters tend to 11 in the real topology while remaining on smooth fibers. For any finite set of primes S, take m_j to be growing powers of a fixed integer divisible by 210 and all primes in S. Then m_j tends to zero p-adically at every p in S, and k_(m_j) tends to 11 there too: the rational expression is regular at m=0. The archimedean limit is the same 11. In fact m_j=210·j! gives one sequence converging at every individual place. This is **not adelic convergence**: its reduced denominators avoid every fixed finite prime set eventually, but exceed one and grow like m_j³. Every parameter in the sequence consequently has some nonintegral finite place, whereas a restricted-product neighborhood of 11 can require integrality at all finite places. The denominator cost moves to new primes instead of appearing at any fixed place. If desired include 11 and enough precision at 5 and 11; then v_11(k_m)=1 and v_5((k_m−1)(k_m−9))=1 eventually, excluding all positive torsion on these fibers as well.

Thus arbitrarily fine *fixed* local neighborhoods of the same smooth parameter cannot bound the least positive section height. In the real/rational normalized CRT comparison one may fix ν=A=1 and B=k, so the separately read Gram coefficients in every fixed empty-mark chart converge at the same places. This is a height obstruction for those finite reads, not equality of exact global parameters, a uniform statement over all charts, or an absolute shtuka.

## Replay

The independent primitive-height scan checks the optimizers through total 120; the parameter scan checks the reduced denominator and the displayed numerator difference for 100 regular models. The theorem uses the inequalities and gcds above, not the cutoff.

```js
const gcd=(a,b)=>b===0n?(a<0n?-a:a):gcd(b,a%b);
function inv(a,b,c){const u=(a+b+c)*(a*b+a*c+b*c),v=a*b*c,g=gcd(u,v);return [u/g,v/g]}
let checked=0;
for(let n=6n;n<=120n;n++){
 let opt=null;
 for(let a=1n;a<n;a++)for(let b=a+1n;b<n;b++){
  const c=n-a-b;
  if(c<=b||b*b===a*c)continue;
  const k=inv(a,b,c);
  if(!opt||k[0]*opt[0][1]<k[1]*opt[0][0])opt=[k,[a,b,c]];
  checked++;
 }
 const m=n/3n,j=n%3n,form=(j===0n?[m-1n,m,m+1n]:j===1n?[m-1n,m,m+2n]:[m-1n,m+1n,m+2n]);
 if(n===7n){if(opt)throw Error("height seven");continue;}
 if(String(opt[1])!==String(form))throw Error("chamber minimum");
}
for(let m=210n;m<=21000n;m+=210n){
 const a=m+2n,b=2n*m+3n,c=3n*m+1n,[u,v]=inv(a,b,c);
 if(v!==a*b*c/6n)throw Error("denominator");
 if((11n*v-u)*6n!==m*(37n*m+59n))throw Error("parameter");
 checked++;
}
console.log(checked);
```
