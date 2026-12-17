# The optimal order-three Pascal bank detects Artin's primitive-root problem for 3

Take the [unique shortest positive Pascal banks](https://github.com/eliottcassidy2000/math/blob/64fea4164bc164bf4ad4871f1412cf637cd9c8f2/research/gilbreath-positive-pascal-banks-uniform-all-order-proof.md). Ask for one dilation that makes **every finite prefix of the canonical infinite bank** admissible as prime offsets. For R=2 and all R≥4 an exact finite minimum exists and can be computed. R=1 has no finite dilation. **R=3 is different: no finite dilation exists if and only if 3 is a primitive root modulo infinitely many primes.** This equivalence is unconditional; the infinitude for the specific base 3 is the Artin question, not proved here.

## The fixed-point test

Write X_i for the unrestricted prefix and `F_R(t)=Rt+B_R` for the fixed-cap tail. For each p, form the union of X_0,…,X_(R−1) and the forward orbit from X_R modulo p. Call p critical when that union fills the field. Multiplication by an integer kills exactly the critical-prime obstructions whose primes divide it, because otherwise it permutes the residue classes. Translation cannot help. The least dilation, when finite, is the product of the critical primes.

For p>2R let `J_i=(R−1)X_i+B_R`. In J-coordinates the affine tail is multiplication by R and its fixed point is zero. With J_R≠0, the tail fills the nonzero classes precisely at primitive-root primes. A non-full orbit has at most (p−1)/2 points, and R prefix points cannot fill its complement. With J_R=0 the orbit is a singleton. Therefore p>2R is critical exactly when R is primitive mod p, J_R≠0 mod p, and p divides some J_i with i<R.

For R≥7 none of the prefix J_i can be zero as an integer. The source's alternating bounds and growth give
```
B_R ≤ 1 − [binom(R,2)−binom(R,3)/(R−4)] X_(R−2),
B_R ≥ 1 − binom(R,2) X_(R−2),
X_(R−1) ≥ (R−3) X_(R−2).
```
The first bracket equals `R(R−1)(R−5)/(3(R−4))` and exceeds R−1 by more than one. These inequalities put the affine fixed point strictly between X_(R−2) and X_(R−1). R=4,5,6 obey the same strict bracket by direct computation. The fixed point is outside the nonnegative prefix for R=2. Thus for these caps the exact critical list comes from small-prime orbit checks and a finite factorization of the prefix product. The [factorial bound](https://github.com/eliottcassidy2000/math/blob/200ee5c0a947f821d2424d843ebe74997adf487d/research/gilbreath-positive-pascal-unrestricted-factorial-asymptotic.md) gives `log D_R=O(R² log R)`. At cap 1 the bank is all nonnegative integers, covering every prime field before dilation.

## Exactly what happens at cap three

The canonical bank starts 0,1,3 and from index n≥2 is `1+2·3^(n−2)`. The prefix now includes the fixed point 1 itself, so its J-mark vanishes over every prime, not just those dividing a fixed nonzero integer. After subtracting 1 the field support for p≠3 is `{−1,0} ∪ 2<3>`. For p≥5 a non-full orbit cannot fill the field even after adding these two classes. At p=2 there is an obstruction; at p=3 there is none. Thus the critical primes are exactly those for which 3 is primitive (including p=2 with multiplicative order one).

For a finite prefix ending at index N, the prime 2 first obstructs at N=1, 5 first obstructs at N=4, and every other primitive-root prime p obstructs first at N=p. In fact the p−1 nonzero orbit entries start at index two; the only way to fill one step early is for −1 to be the final orbit element, equivalent to `2·3^(−1)=−1 mod p`, hence p=5. This gives an exact product formula for every finite-prefix dilation. Under [Hooley's GRH theorem](https://www.degruyterbrill.com/document/doi/10.1515/crll.1967.225.209/html), the order-three dilation consequently satisfies `log D_(3,N) ∼ δ_3 N` for the positive Artin density δ_3. Without that input the exact critical-prime equivalence still holds; it is not an unconditional growth claim.

## Replay for finite caps

For R=2,4,5,6,7,8,9,10, the exact minimal dilations are respectively 2,30,10,597190,12220130,4370170,10,3404207331722519001878610. The marked fixed-point move combines the [affine tangent coordinate gate](https://github.com/eliottcassidy2000/absolute-shtuka/blob/8730d2425be368faf35b967ac98a540f7005bddf/sources/project03-affine-tangent-marks-projective-palette.md), the [divisor/Fibonacci clock](https://github.com/eliottcassidy2000/math/blob/020dcabbc1ec278a8722ebf1c97ee6c49008bfe0/research/first-42-divisor-clock-fibonacci-full-period.md), and the [physical port collision](https://github.com/eliottcassidy2000/math/blob/5668eb1a7cec64df0c63803c05d250fb659d4be1/research/gilbreath-arbitrary-rank-synchronized-bridge-singular-series.md): one precise zero turns a finite divisibility screen into a primitive-root obstruction problem. The result is about simultaneous admissibility of all finite prefixes, not actual simultaneous primality or the leading Gilbreath column.

```js
const X=[0n,1n,3n], B=[1n,1n];
function factors(v){if(v<0n)v=-v;if(!v)throw Error("zero");const P=[];
 for(let p=2n;p*p<=v;p++)if(v%p===0n){P.push(p);while(v%p===0n)v/=p;}
 if(v>1n)P.push(v);return P;}
const want={2:[2],4:[2,3,5],5:[2,5],6:[2,5,11,61,89],7:[2,5,13,23,61,67],8:[2,5,7,149,419],9:[2,5],10:[2,3,5,17,47,233,2417,25541,68659,143807]};
for(let r=2;r<=10;r++){
 let c=1n,A=0n;for(let i=0;i<=r-2;i++){A+=((r-i)%2?1n:-1n)*c*X[i];c=c*BigInt(r-i)/BigInt(i+1);}
 B[r]=A+1n;X[r+1]=BigInt(r)*X[r]+B[r];
 if(r===3){if(B[r]!==-2n||X[r]!==7n)throw Error("exception");continue;}
 const P=new Set();
 for(let p=2n;p<=2n*BigInt(r);p++)if(factors(p)[0]===p)P.add(p);
 for(let i=0;i<r;i++)for(const p of factors(BigInt(r-1)*X[i]+B[r]))P.add(p);
 const C=[];
 for(const p of P){
  const mod=x=>(x%p+p)%p,S=new Set(X.slice(0,r).map(mod)),seen=new Set();let t=mod(X[r]);
  while(!seen.has(t)&&BigInt(S.size)<p){seen.add(t);S.add(t);t=mod(BigInt(r)*t+B[r]);}
  if(BigInt(S.size)===p)C.push(Number(p));
 }
 if(C.sort((a,b)=>a-b).join()!==want[r].join())throw Error([r,C]);
}
```
