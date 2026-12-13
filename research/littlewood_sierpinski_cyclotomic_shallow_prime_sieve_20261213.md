# Deep-order Sierpiński cover barriers for four smaller candidates

The following are restrictions on **finite prime covers only**. The [PrimeGrid candidates](https://www.primegrid.com/forum_thread.php?id=13913) remain unresolved. No positive-exponent prime witness is asserted.

| k | Forced base prime ℓ in doubling orders | Required depth a | At least this many covering primes with ℓ^a dividing their order | Largest cover prime at least |
|---:|---:|---:|---:|---:|
| 21181 | 9587737 | 3 | 63,418,528,195,211,953,148 | 111,787,821,244,824,231,120,882,435,799,134,269,685,689 |
| 22699 | 1429 | 2 | 145,758 | 595,287,624,157 |
| 24737 | 541 | 3 | 1,719,298 | 544,468,738,288,917 |
| 55459 | 2113 | 4 | 442,259,421,729 | 17,632,142,115,111,425,589,622,339 |

## Two ways to bound a shallow layer

Use the [signed prime seeds and verified order factorizations](https://github.com/eliottcassidy2000/math/commit/2ee8db5170d084cfca1331b311eed027f2cc505d) and [CRT-progression depth reduction](https://github.com/eliottcassidy2000/math/commit/b3209eab7109f99c41ec290c130129d1a22519e8). At a signed seed n=−r with k+2^r prime, let ℓ divide that prime's doubling order. Restrict to n≡−r mod D where D is the ℓ-free part of the hypothetical cover period. No covering prime at depth zero can hit this progression. A prime q whose order has ℓ-adic depth a covers at most fraction 1/ℓ^a and satisfies
```
q ≡ 1 mod 2ℓ^a,     q | F_a = k^(ℓ^a) + 2^(rℓ^a).
```
The second condition follows by raising the congruence to the odd power ℓ^a, since the order divides Dℓ^a.

For the first layer, the direct sieve below tests all q≡1 mod 2ℓ up to 2^b, discarding only candidates with a prime factor ≤1000. Every candidate in these three ranges is >1000, so no prime was dropped; residual composites are allowed in the returned upper lists.

| k | b | All surviving divisors of F_1 in that range | Depth-one count upper bound |
|---:|---:|---|---:|
| 22699 | 28 | 67131563 | 1327 |
| 24737 | 34 | 155809 | 271 |
| 55459 | 33 | 71843, 126781, 7120811 | 899 |

If there are s such small survivors, the count of depth-one primes is at most s+floor((rℓ+1)/b), since F_1<2^(rℓ+1) and every other distinct prime costs at least b bits in the prime product.

For an unsieved layer put H=ℓ^a. A product of N distinct admissible primes exceeds (2H)^N N!, hence exceeds (8HN/11)^N by the integral bound N!≥(N/e)^N and e<11/4. This supplies the other exact count caps:
```
21181: a=1  <= 5935305,  a=2 <= 28404011345780
24737: a=2  <= 142892
55459: a=2  <= 1483702,  a=3 <= 2075863207
```
Each cap is checked with integer powers, not a floating logarithm. If the capped layers leave C/ℓ^a of the progression uncovered at the next depth a, then each additional prime covers at most 1/ℓ^a, forcing C different primes in the progression 1 mod 2ℓ^a. The lower bound on the largest prime is 2ℓ^a C+1. This gives the table.

## Reusable period consequence

The signed-order menus in the pinned certificate have ℓ-adic valuation at most one for each of these four choices of ℓ, and the seed forces valuation one in every menu LCM. Thus depth a multiplies the earlier minimum LCM by ℓ^(a−1). It can also multiply the [independent extra-prime support bound](https://github.com/eliottcassidy2000/math/commit/bd1a6d4e4acf99a843b6d831ffb142f7b95e6c1b), since ℓ already belonged to the signed support. In particular the common period for 55459 is at least 7,733,590,332,791,739,730,902,839,617,380, conditional on existence of a finite cover.

## Exact replay

The first signed seeds are checked by trial division. The small modular sieve uses exact integer candidates below 2^34, then BigInt modular arithmetic.

```js
function shallow(k,r,l,B){
 const M=2*l,N=Math.floor((B-1)/M),bad=new Uint8Array(N+1),small=new Uint8Array(1001).fill(1);small[0]=small[1]=0;
 for(let p=2;p*p<=1000;p++)if(small[p])for(let j=p*p;j<=1000;j+=p)small[j]=0;
 const inv=(a,p)=>{let v=0,w=1,u=p,b=a%p;while(b){let d=Math.floor(u/b);[u,b]=[b,u%b];[v,w]=[w,v-d*w];}return ((v%p)+p)%p;};
 for(let p=3;p<=1000;p+=2)if(small[p]&&M%p){const b=p-inv(M,p);if((M*b+1)%p)throw Error("inverse");for(let t=b;t<=N;t+=p)bad[t]=1;}
 const pow=(a,e,m)=>{let z=1n;for(;e;e>>=1n,a=a*a%m)if(e&1n)z=z*a%m;return z;};
 let checked=0,good=[];for(let t=1;t<=N;t++)if(!bad[t]){
  const q=BigInt(M*t+1);checked++;
  if((pow(BigInt(k),BigInt(l),q)+pow(2n,BigInt(r*l),q))%q===0n)good.push(q.toString());
 }
 return {k,r,l,B,N,checked,good};
}
const prime=x=>{for(let j=2;j*j<=x;j++)if(x%j===0)return false;return x>1;};
const rows=[
 [21181,28,9587737,0,0,[],[5935305n,28404011345780n],496891802342748120n,1000003n],
 [22699,26,1429,28,1,["67131563"],[],12083681160n,1000003n],
 [24737,17,541,34,1,["155809"],[142892n],14763197520n,457279n],
 [55459,14,2113,33,3,["71843","126781","7120811"],[1483702n,2075863207n],819749893023180n,1000003n]
];
for(const [k,r,l,b,s,good,extra,old,newP] of rows){
 const ell=BigInt(l),R=BigInt(r),P=k+2**r;
 if(!prime(l)||!prime(P)||(P-1)%l||(P-1)%(l*l)===0)throw Error("seeds");
 let u=1n;for(let j=0;j<(P-1)/l;j++)u=2n*u%BigInt(P);
 if(u===1n)throw Error("order");
 const cap=b?[BigInt(s)+(R*ell+1n)/BigInt(b),...extra]:extra;
 if(b&&shallow(k,r,l,2**b).good.join()!==good.join())throw Error("shallow sieve");
 for(let j=b?1:0;j<cap.length;j++){
  const H=ell**BigInt(j+1),N=cap[j]+1n;
  const e=BigInt((((8n*H*N)**256n)/(11n**256n)).toString(2).length-1);
  if(N*e<=256n*(R*H+1n))throw Error("product");
 }
 const a=BigInt(cap.length)+1n,H=ell**a;
 const C=H-cap.reduce((sum,n,j)=>sum+n*ell**(a-BigInt(j+1)),0n);
 if(C<=0n)throw Error("not a depth obstruction");
 console.log(k,[a,C,2n*H*C+1n,old*ell**(a-1n)*newP].map(String));
}
```
