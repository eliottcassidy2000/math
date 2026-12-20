# Genuine CRT trade reversals on the same two explicit nested backgrounds

[Heraclitus](https://github.com/eliottcassidy2000/math/blob/af72fb4b126eb4b7af4f85f16fde309be65f9c31/research/heraclitus-gilbreath-crossed-triple-background-reversal.md) found rational trade reversals. [Gauss's independent construction](https://github.com/eliottcassidy2000/math/blob/1ed5ddd672d2d916f687bbaa7d06c6f93f5aa61f/research/gauss-gilbreath-crt-six-prime-background-reversal.md) supplies six genuine primes and proves the existence of suitable real-prime backgrounds. Here a separate affine family has **two verified prime instances and the same two explicit nested prime backgrounds**. The backgrounds also work uniformly for every sufficiently large genuine instance in the family. Infinitely many such instances follow conditionally from Dickson's conjecture.

## Trade and named backgrounds

Write m=952168+3808672k and n=m−392. The two triples of reciprocal weights are

    A = (347/m,14/n,98/n)
    B = (4/m,343/m,112/n).

Thus the masses match exactly at 347/m+112/n. The second and third elementary differences are both strictly positive, and their ratio is
```
λ = (e_3(A)−e_3(B))/(e_2(A)−e_2(B))
  = (347m−112n)/(m²−n²)
  = (235m+43904)/(392(2m−392)).
```
Indeed 4·343=14·98; the cross term in e_2 is the same and the remaining two terms differ by 1372(1/n²−1/m²). For m≥952168, direct cross multiplication gives 29/100<λ<31/100. This uses two reciprocal clocks sharing one total, not simple dilation of a fixed trade.

The primes p=27+1/x, in weight order, are:

| k | Triple A | Triple B |
| --: | --- | --- |
| 1728906 | 18976475027, 470345487499, 67192212523 | 1646209206277, 19197775027, 58793185961 |
| 2895621 | 31782338867, 787747969819, 112535424283 | 2757117894397, 32152978387, 98468496251 |

Use **all primes from 389 through 199193** for the smaller background and **all primes from 389 through 14270611** for the larger. There are 17843 and 926414 primes, respectively, with reciprocal shifted masses between 0.7200033 and 0.7200034, and between 1.0200000 and 1.0200001, respectively. Both masses, even after adding the trade, are strictly between log 2 and log 3. Every traded prime is above both endpoints.

Write C_j=∏(1−j/(p−27)) on the background, j=1,2,4. The difference in the scores is the positive e_2 difference multiplied by
```
L(λ) = 4(1−λ)C_1 + 16(2λ−1) C_2 + 16(1−4λ) C_4 .
```
Outward rational product bounds give **L<0 on the smaller background** and **L>0 on the larger**, at both endpoints λ=.29 and .31. Linearity therefore gives the signs for the whole interval, not merely at the two numerical fixtures. Thus the same trade prefers B and then A along one increasing family of fresh primes. These are score comparisons, not assertions that any of the banks is optimal or that the traded sites are consecutive primes.

## The unbounded conditional family

Each shifted reciprocal is an integer on the displayed m progression, giving six distinct linear prime forms with positive slopes, in order:
```
constants: 2771, 68011, 9739, 238069, 2803, 8525
slopes:    10976, 272048, 38864, 952168, 11104, 34006
```
The family is admissible. If a prime divides both the slope and constant of one form, it divides that form at the first verified k, so it must equal that verified prime. But each verified prime is larger than the corresponding slope. Hence no form is identically zero modulo any prime. For primes greater than six, the six forms then exclude at most six residues. For 2,3,5 the verified k is itself an available residue. Dickson's conjecture now gives arbitrarily large k with all six primes; eventually they lie beyond both fixed backgrounds and their common mass tends to zero. No prime-tuple prediction is used for the two finite fixtures.

## Exact replay

```js
const M=10n**36n,N=14270611;
const S=[10976,272048,38864,952168,11104,34006],O=[2771,68011,9739,238069,2803,8525];
for(const k of [1728906,2895621]){
 const P=O.map((a,i)=>a+k*S[i]);
 if(new Set(P).size!==6) throw Error("distinct");
 for(const p of P){
  if(!Number.isSafeInteger(p)||p<=N||p%2!==1)throw Error("range");
  for(let d=3;d*d<=p;d+=2)if(p%d===0)throw Error("prime");
 }
 const m=952168n+3808672n*BigInt(k),n=m-392n;
 const numer=347n*m-112n*n,denom=m*m-n*n;
 if(100n*numer<=29n*denom||100n*numer>=31n*denom)throw Error("ratio");
}
const Q=new Uint8Array(N+1);
for(let i=2;i*i<=N;i++)if(!Q[i])for(let a=i*i;a<=N;a+=i)Q[a]=1;
let z=[[M,M],[M,M],[M,M]], slo=0n,shi=0n,count=0;
for(let p=389;p<=N;p++)if(!Q[p]){
 const b=BigInt(p)-27n;
 slo+=M/b;shi+=(M+b-1n)/b;count++;
 for(let j=0;j<3;j++){
  const a=b-[1n,2n,4n][j];
  z[j]=[z[j][0]*a/b,(z[j][1]*a+b-1n)/b];
 }
 if(p!==199193&&p!==N)continue;
 const [c,l,h,sign]=p===N?[926414,10200000n,10200001n,1]:[17843,7200033n,7200034n,-1];
 if(count!==c||10n**7n*slo<=l*M||10n**7n*shi>=h*M) throw Error("mass");
 for(const v of [29n,31n]){
  const F=[4n*(100n-v),16n*(2n*v-100n),16n*(100n-4n*v)];
  let lo=0n,hi=0n;
  for(let j=0;j<3;j++){lo+=F[j]*z[j][F[j]<0n?1:0];hi+=F[j]*z[j][F[j]<0n?0:1];}
  if(sign<0?hi>=0n:lo<=0n)throw Error("score");
 }
}
```

The [common-tail cone](https://github.com/eliottcassidy2000/abstract-structures/blob/48d759e7f3e0f1823418f8a710fc9f5037192011/abstract-concepts/gilbreath-crt-common-tail-continuation-cone.md) gives the signed common-background comparison. The [equal-mass crossed fixture](https://github.com/eliottcassidy2000/math/blob/5df3e9fcdfd8cbdcbfb39036c1b8da2deaca2242/research/hardy-gilbreath-crt-equal-mass-crossed-triple-fixture.md) separates matching mass from matching score. The [affine ternary lift](https://github.com/eliottcassidy2000/math/blob/20c8317069d0d0a1ddf5655ede9107837ad7d060/research/nemenyi-gilbreath-ternary-trade-affine-lifts-unbounded-precision.md) motivates checking admissibility separately from finite prime witnesses. Unlike the [deep cube-spaced case](https://github.com/eliottcassidy2000/abstract-structures/blob/9b25c90328b35e6790141ee8c937073f28d83eaa/abstract-concepts/gilbreath-crt-spaced-trades-cannot-reverse.md), each triple here has multiple comparable scales.
