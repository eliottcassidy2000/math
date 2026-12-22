# All-height short-antiperiod obstruction

This closes [Riemann's remaining finite range](https://github.com/eliottcassidy2000/math/blob/e2e555b70a3b620305fe3ed6edfc8657fa646561/research/riemann-principia-collatz-short-antiperiod-denominator-escape.md).

**Theorem.** For integers p>q≥1, D=2^p−3^q>0, if an integer m<5p/8 has D≤2^m+1 then (p,q) is (2,1), (5,3), or (8,5). Hence every legal separated band in Riemann's note is excluded, without a restriction on the parity of the antiperiod.

### Large and middle clocks

Apply the real-field [Bugeaud–Mignotte–Siksek Theorem 9.4](https://annals.math.princeton.edu/wp-content/uploads/annals-v163-n3-p05.pdf#page=16) (Matveev) to 3^q 2^(−p)−1. There are two positive rational bases, degree 1, exponent bound p, height parameters log 2,log 3. The constant 1.4·30^5·2^4.5·log 2·log 3 is <10^9, giving log(D/2^p)>−10^9(1+log p). The assumed upper bound gives log(D/2^p)≤(1−3p/8)log 2. These are incompatible at p=10^12, and the discrepancy increases thereafter by differentiation.

Write α=log 2/log 3 and a/b=5409303924479/8573543875303 in lowest terms. The interval certificate below proves 2·10^12 |a log 3−b log 2|<log 3. For integer p≤10^12, p a−b q is a nonzero integer because b>10^12. Consequently |pα−q|≥1/b−p|α−a/b|>1/(2b). For p≥128, the assumed upper bound D/2^p≤2^(1−3p/8) and −log(1−u)≤2u for u≤1/2 give |pα−q|≤2^(2−3p/8)≤2^−46<1/(2b), a contradiction. Thus only p<128 remains.

### Exact replay

The log formula log((1+x)/(1−x))=2Σ x^(2i+1)/(2i+1) gives log 2 at x=1/3 and log 3 at x=1/2. Scale by 10^70, use 150 terms, each floored. Individual rounding errors total <150; the scaled positive tail is <1 by geometric majorization by 2·10^70·2^−301/(301·(1−1/4)). The true scaled logarithms lie between their computed integers and those integers plus 151.

```js
const S=10n**70n,a=5409303924479n,b=8573543875303n,P=10n**12n;
function log(n,d){
  let out=0n;
  for(let i=0n;i<150n;i++){
    const j=2n*i+1n;out+=(2n*S*n**j)/(d**j*j)
  }
  return out
}
function abs(x){return x<0n?-x:x}
function gcd(x,y){while(y){let z=x%y;x=y;y=z}return x}
let x=log(1n,3n),y=log(1n,2n);
if(gcd(a,b)!==1n||b<=P)throw Error("carrier");
if(2n*P*(abs(a*y-b*x)+151n*(a+b))>=y)throw Error("interval");
if(2n*b>=2n**46n)throw Error("middle comparison");
let hits=[];
for(let p=1;p<128;p++)for(let q=1;q<p;q++){
  let D=2n**BigInt(p)-3n**BigInt(q),m=Math.floor((5*p-1)/8);
  if(D>0n&&D<=2n**BigInt(m)+1n)hits.push([p,q,D.toString(),m])
}
console.log(hits); // [[2,1,"1",1],[5,3,"5",3],[8,5,"13",4]]
```

Since z^m=−1 modulo g implies g|2^m−(−1)^q, g≤2^m+1. A legal separated band, with even r≥2, L≥1,K=Lr, satisfies 2K<min(p−q,2q−p) and m=L(2r+1)<5p/8 as in Riemann's note. It has 2K≥4 whereas all three exceptions have min(p−q,2q−p)≤2. Hence D cannot equal g for any height in this family. This does not cover general Collatz cycles.

Archive mechanisms: [October last-dip residual lengths via continued fractions](https://github.com/eliottcassidy2000/math/commit/0bc10c71d65234987c66d30988d7b78f00baf506) motivates one rational clock approximation; [13–293 Pell splice and 15–21–35 difference triangle](https://github.com/eliottcassidy2000/math/commit/7f44f31319a6a665aabd7352a5d2e5fc6d8ecd78) motivates retaining all integer exceptions; [Tsuji/Kuzmin-Linnik/discrepancy synthesis](https://github.com/eliottcassidy2000/math/commit/57eaec838d417a46f763644d389c0c7d7ce2eab8) motivates separating quantitative large height from a fixed arithmetic interval.


## Stronger clock classification up to 95% of p

The same rational interval gives a much larger short-antiperiod regime than the separated bands. If gcd(p,q)=1, D>1 and 0<m<19p/20, then full clock antiperiod z^m=−1 mod D occurs **exactly** at (p,q,m)=(3,1,2),(5,3,2),(8,5,6). This is a clock classification: a physical cycle requires the additional exact carry condition.

For p≥10^12 the hypothesized bound gives log(D/2^p)≤(1−p/20)log 2, still incompatible with the Matveev bound above (at 10^12, the slope cost exceeds 3.46·10^10 while the logarithmic cost is below 2.87·10^10, and the discrepancy increases). For 960≤p≤10^12 the same rational carrier gives an error >1/(2b), whereas the hypothesis gives ≤2^(2−p/20)≤2^−46. For p<960 enumerate as follows, using the preceding gcd function. The divisibility test is necessary; the resulting three candidates all satisfy the original unit relations with z=3 mod 5, z=2 mod 5, and z=11 mod 13 respectively, and these are antiperiods.

```js
let hits95=[];
for(let p=1;p<960;p++)for(let q=1;q<p;q++){
  if(gcd(BigInt(p),BigInt(q))!==1n)continue;
  let D=2n**BigInt(p)-3n**BigInt(q),max=Math.floor((19*p-1)/20);
  if(D<=1n||D>2n**BigInt(max)+1n)continue;
  for(let m=1;m<=max;m++)if((2n**BigInt(m)+(q%2?1n:-1n))%D===0n)
    hits95.push([p,q,m,D.toString()]);
}
console.log(hits95); // [[3,1,2,"5"],[5,3,2,"5"],[8,5,6,"13"]]
```

This extends the band restriction m<5p/8 and the independent m≤q closure to a substantially wider clock family, without claiming unrestricted cycle exclusion.
