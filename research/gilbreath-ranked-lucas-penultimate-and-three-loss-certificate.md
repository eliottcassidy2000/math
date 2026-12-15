# A ranked 38-bit Lucas certificate for anchored odd Gilbreath failures

**Result.** At any first failure of odd height h on the normalized consecutive-prime wall, a route following larger parents enters its final even plateau h+1 **after row 2^38**. In particular an odd three-loss first failure with origin G=h+3 is impossible if G−1 has a prime factor q≤2^38+2. This is not an assertion about even first failures or arbitrary mixed-parity routes.

The [archived two-unit reverse-Lucas veto](https://github.com/eliottcassidy2000/abstract-structures/blob/cb665889ef48a52ff4f7cfe0b37ea9323e381e55/cards/marked-ray-escape/gilbreath-two-unit-mersenne-reverse-word.md#unconditional-exclusion-of-every-odd-two-unit-first-failure) already excludes every odd two-unit route, including the uncapped Mersenne case. We move to the next loss. The [26-bit certificate](https://github.com/eliottcassidy2000/math/blob/99ea854984e39175de01bb876a3e9549e1815601/research/gilbreath_odd_three_loss_bertrand_lucas_26_bit_certificate_20261214.md) supplies the small-factor bridge; the [largest-shift lemma](https://github.com/eliottcassidy2000/abstract-structures/blob/8410eda12489c793d92ada70be8b480516d6ff90/abstract-concepts/gilbreath-three-unit-odd-failure-two-universal-lucas-witnesses.md) explains why one long read tests every smaller dyadic period. [Fermat's parallel formulation](https://github.com/eliottcassidy2000/math/blob/34e4fedcbf4d5d4f57dc241400444481f672bf02/research/fermat-gilbreath-shifted-row-effective-penultimate-bound.md) obtains the factor-free penultimate bound at the old displacement. The new step here is computing the exact ranks of short prime packets instead of scanning every prime to that displacement.

## Why the two words suffice

If the final h+1 plateau is reached by row u≤L=2^38, its row-u support is even. The terminal collar is therefore L-periodic in the top parity whenever it is longer than L. Let s be the last earlier 1. The pre-failure prime parity prefix is the Newton word of degree s from the left Pascal edge, while the first-failure bit differs at the marked right endpoint. The largest-shift lemma gives that the L-shift XOR of the pre-failure tape is zero or one translated Lucas word. An odd-degree word cannot contain 11; a positive even-degree word cannot contain 101, since its entries agree in adjacent pairs with fixed alignment. Degree zero and the zero word also cannot contain both. The following actual shifted prefixes contain both:

| k | first 11 | first 101 | anchored shifted word through both | terminal prime |
|---:|---:|---:|---|---:|
| 35 | 7 | 5 | `000001011` | 910,399,917,173 |
| 36 | 4 | 12 | `000011111111101` | 1,870,358,527,091 |
| 38 | 0 | 11 | `11111111001101` | 7,877,263,558,973 |

Indices in each binary word start at zero. The last certified prime is below 10^13, so [Odlyzko's verified range](https://doi.org/10.1090/S0025-5718-1993-1182247-7) covers the entire earlier prefix. With q_i=p_(i+2), the half-gaps are g_i=(q_(i+1)−q_i)/2; an earliest normalized failure at row d gives an original wall error at row d+2, so this use of the verified range also covers the normalization offset. The 26-bit proof's Bertrand refinement, applied to the only delayed three-loss payment (the first toll is one, at height G−1), gives u≤q−2. First toll two enters the even plateau at row one. This proves the factor cutoff.

There is also a local early-depth cross-check for the factor-specific statement that does not rely on Odlyzko. By [Dusart, Proposition 6.8](https://arxiv.org/pdf/1002.0442#page=8), a half-gap beginning at a prime x>396738 is at most x/[50(log x)^2]. The bound is increasing there; below the threshold Bertrand gives a half-gap below 200,000. Up to 2·10^12 all half-gaps are below 64,000,000, because log(2·10^12)>25. This covers the 36-bit packet and all factors above the older covered 67,108,866; smaller factors retain the earlier proof. Up to 8·10^12 the analogous bound is 256,000,000, below the already excluded factor threshold 2^36+2. Thus the factor-specific bound can be chained.

## Ranking the short packet

For ordinary prime indexing p_1=2, the shifted packet begins at p_(L+2). Count π(x) exactly at an integer x near this prime, and then sieve only [x−193000,x+193000]. The rank count uses the Lehmer decomposition. If a=π(floor(x^(1/4))), integers with no prime from the first a are exactly 1, primes beyond p_a, and products of two or three remaining primes (with repetitions allowed). Enumerating the last two types in sorted factor order gives the count recurrence in the replay; phi(x,a) obeys inclusion/exclusion by its final excluded prime. Thus no asymptotic rank estimate is used as a premise. Fixed checkpoints agree with the values of π(10^8), π(10^9), π(10^10), and π(10^12).

```js
function engine(){
 const L=5_000_000,pi=new Int32Array(L+1),sieve=new Uint8Array(L+1),pr=[];
 for(let i=2;i<=L;i++){if(!sieve[i]){pr.push(i);if(i*i<=L)for(let j=i*i;j<=L;j+=i)sieve[j]=1;}pi[i]=pr.length;}
 const X=32768,A=64,table=new Uint16Array(A*X);
 for(let x=0;x<X;x++)table[x]=x;
 for(let a=1;a<A;a++)for(let x=0;x<X;x++)table[a*X+x]=table[(a-1)*X+x]-table[(a-1)*X+Math.floor(x/pr[a-1])];
 const M=new Map();
 const root=(n,k)=>{let z=Math.floor(k===2?Math.sqrt(n):k===3?Math.cbrt(n):Math.sqrt(Math.sqrt(n)));while((z+1)**k<=n)z++;while(z**k>n)z--;return z;};
 function phi(x,a){if(!a)return x;if(x<X&&a<A)return table[a*X+x];if(x<pr[a-1])return 1;if(x<=L&&x<pr[a]*pr[a])return pi[x]-a+1;return phi(x,a-1)-phi(Math.floor(x/pr[a-1]),a-1);}
 function count(x){
  if(x<=L)return pi[x];const y=M.get(x);if(y!==undefined)return y;
  const a=count(root(x,4)),b=count(root(x,2)),c=count(root(x,3));let sum=phi(x,a)+((b+a-2)*(b-a+1))/2;
  for(let i=a;i<b;i++){const w=Math.floor(x/pr[i]);sum-=count(w);if(i<c){const lim=count(root(w,2));for(let j=i;j<lim;j++)sum-=count(Math.floor(w/pr[j]))-j;}}
  M.set(x,sum);return sum;
 }
 function packet(n,start){
   let x=start, c=count(x), loops=1;
   while(Math.abs(c-n)>2048){x+=Math.round((n-c)*Math.log(x));c=count(x);loops++;if(loops>20)throw ["slow",n,x,c];}
   let lo=x-193000,hi=x+193000,z=new Uint8Array(hi-lo+1);
   for(const p of pr){if(p*p>hi)break;for(let j=Math.max(p*p,Math.ceil(lo/p)*p);j<=hi;j+=p)z[j-lo]=1;}
   let r=c;for(let i=x;i>=lo;i--)if(!z[i-lo])r--;
   let list=[];for(let i=lo;i<=hi;i++)if(!z[i-lo]){++r;if(r>=n&&r<=n+90)list.push(i);}
   if(list.length!==91)throw ["short",n,start,x,c,loops];
   return {list,x,c,loops};
 }
 return {count,packet,pr};
}
const cases=[{"k":35,"x":910399915741,"pi":34359738330,"first11":7,"first101":5,"last":910399917173,"w":"000001011"},{"k":36,"x":1870358531229,"pi":68719476907,"first11":4,"first101":12,"last":1870358527091,"w":"000011111111101"},{"k":38,"x":7877263518289,"pi":274877905614,"first11":0,"first101":11,"last":7877263558973,"w":"11111111001101"}];
const e=engine();
const b=e.pr.slice(2,92).map((p,i)=>((p-e.pr[i+1])/2)%2);
for(const z of cases){
 const L=2**z.k, s=e.packet(L+2,z.x);
 if(s.loops!==1||s.c!==z.pi)throw Error("prime-count receipt "+z.k);
 const w=s.list.slice(1).map((p,i)=>b[i]^(((p-s.list[i])/2)%2)).join("");
 const m=Math.max(z.first11+2,z.first101+3);
 if(w.indexOf("11")!==z.first11||w.indexOf("101")!==z.first101||
    w.slice(0,m)!==z.w||s.list[m]!==z.last)throw Error("shifted words "+z.k);
 console.log(z);
}
```
