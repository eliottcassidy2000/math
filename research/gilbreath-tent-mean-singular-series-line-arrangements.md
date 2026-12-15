# The fixed-translation slope has an exact mean singular series

The [CRT mean span correction](https://github.com/eliottcassidy2000/math/blob/7efc581d5b125d145f37324b854c240c5a786aff/research/gilbreath-mod-seven-sharp-tent-exact-onset-and-thirteen-word-dictionary.md) gives the average cost of the wheel. A separate average describes fluctuations of the Hardy–Littlewood singular series along the same scale ray. For a fixed minimum shift, it is controlled by the *affine line arrangement*, not by the size of the span. This is an unconditional average of local weights, not an average prime-count theorem.

Fix h_i=m+s z_i, where m>0, z is a fixed nonnegative integer row, and s=r+Wt>0. Put B_i=sum of the first i entries of z, k=length(z)+1, and use offsets 2im+2B_i s (i=0,...,k−1). Write S(s) for their singular series and ν_q(s) for the number of distinct offsets mod q. Then
```
lim_(N→∞) (1/N) Σ_(1≤t≤N) S(r+Wt)
 = ∏_q [ E_t mod q (1−ν_q(r+Wt)/q) / (1−1/q)^k ].
```
At primes dividing W the factor is evaluated at the fixed scale residue. For primes not dividing W, its numerator is the proportion of pairs (a,s) mod q outside the zero lines a+2im+2B_i s=0. If an entrance residue is also imposed, compatible fixed entrance residues at the relevant primes must instead be handled as the corresponding conditioned factors; no entrance restriction is imposed here.

## Generic factor and exact census

Away from finitely many primes, the rational arrangement for m=1 reduces with the same parallel classes and concurrence multiplicities. To see this exclude divisors of 2mW and of all nonzero direction minors and nonzero three-line determinants, and primes ≤k. The number of pairs outside the lines is exactly q²−kq+D, where
```
D = Σ_(finite rational intersection points P) (multiplicity(P)−1).
```
A point on b lines was over-subtracted by b−1 when line sizes were added. Thus the generic factor is (1−k/q+D/q²)/(1−1/q)^k. This differs in its second-order term between the three optimal mod-seven slopes:
```
slope    word     #2-fold    #3-fold    #4-fold    #6-fold      D
 78      9558       101         4          6          0        127
170      1639       112         8          0          1        133
176     12700       110         8          3          0        135
```
One generic wheel prime favors slope 176 over slope 78, but the full products need not have this ordering: the finitely many exceptional factors are not shared. In particular, the sixfold concurrency at slope 170 would be mispriced by counting pairs without identifying coincident intersection points. The mod-five slopes 62 and 50 analogously have D=79 and 77.

## Why the infinite product can be averaged

For a fixed finite truncation this is just CRT. To pass to all primes, first take y beyond the fixed exceptional primes listed above. Then no offset difference is identically zero mod any q>y: differences with equal B_i are fixed nonzero constants and the others each have at most one root in t mod q. The absolute logarithm of the tail factors is bounded by a constant times
```
Σ_(q>y) 1/q² + Σ_(y<q≤C N and q divides some offset difference) 1/q.
```
Its average over t≤N is O(1/y+log(N)/N), by counting each pair's collision class as O(N/q+1). The series and all its finite truncations have uniformly bounded second moment: bound each by the product of fixed powers of f(|P_j−P_i|)=|P_j−P_i|/φ(|P_j−P_i|), apply Hölder over pairs, and use the bounded moments of f on initial intervals as in [the thin-translation sieve](https://github.com/eliottcassidy2000/math/blob/4ab13c2e0811c127d870c6cf7954d76513ec8467/research/gilbreath-thin-translation-consecutive-prime-density.md). For nonconstant differences the arguments over t are distinct in an interval of size O(N), and constant differences are harmless. On the set where the tail logarithm is small the truncation error is small in mean; the complementary set has small measure by Markov and contributes little by Cauchy–Schwarz. If a small factor vanishes, the full product and truncation both vanish; the tail argument applies to the same nonnegative products regardless. This proves the stated limit.

## Exact replay

```js
const z={
 87:[0,0,1,3,6,2,7,2,6,3,1,0,0],
 155:[0,0,1,3,0,4,9,4,0,3,1,0,0],
 9558:[1,1,0,2,5,1,6,0,7,0,6,1,5,2,0,1,1],
 1639:[3,3,4,6,9,5,0,6,13,6,0,5,9,6,4,3,3],
 12700:[4,4,3,1,4,8,13,7,0,7,13,8,4,1,3,4,4]};
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
const frac=(a,b)=>{if(b<0){a=-a;b=-b} const d=gcd(a,b);return a/d+"/"+b/d};
const expected={87:79,155:77,9558:127,1639:133,12700:135};
for(const [w,row] of Object.entries(z)){
 const B=[0];for(const t of row)B.push(B.at(-1)+t);
 const P=new Map();
 for(let i=0;i<B.length;i++)for(let j=i+1;j<B.length;j++){
  const b=B[j]-B[i], a=i-j;if(!b)continue;
  const key=frac(a,b)+","+frac(-2*i*b-2*B[i]*a,b);
  if(!P.has(key))P.set(key,new Set());
  P.get(key).add(i).add(j);
 }
 const counts={};let D=0;
 for(const v of P.values()){counts[v.size]=(counts[v.size]??0)+1;D+=v.size-1;}
 if(D!==expected[w])throw Error(w);
 console.log(w,counts,D);
}
```
