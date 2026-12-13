# A203069: exact fifth consecutive unread-prime pair

**Status: PROVED by exhaustive replay with exact arithmetic.** The fifth pair of consecutive primes whose primality is never queried by the A203069 greedy algorithm is **8,756,029,566,533 and 8,756,029,566,539**. Both numbers still appear in the permutation. This is a finite result and does not claim infinitely many pairs.

Start strictly after the [verified fourth center](https://github.com/eliottcassidy2000/math/blob/543ab9c57ea63aa0c87669cf22af9dc825bf72e5/research/a203069_fourth_double_miss_and_collar_asymmetry_20261213.md), 2,722,857,425,027. The [exact collar criterion](https://github.com/eliottcassidy2000/math/commit/26eb331f45cae4eb1102ee963081c6698f0d29eb) requires p≡47 mod 210, all p+b prime for b in {−30,−28,−24,−18,−16,−10,−6,−4,0,6,12}, and both p−36 and p−34 composite.

Extend the wheel from modulus 210 through prime 31: it has 2,177,280 classes modulo 200,560,490,130. Adding each successive digit in increasing order preserves sorted classes, because they occupy disjoint successive blocks of the previous modulus. Then scan by increasing wheel block and sieve with divisors through 997. No required prime in the interval is as small as any sieve divisor, so this cannot discard a true core. Of 65,495,958 wheel candidates in the interval, 41,103 pass through 997 and two pass the compositeness filters; trial division certifies all eleven required primes at both remaining centers. Strong pseudoprime tests are used exclusively to discard composites, never to assert primality.

| Center | Left collar p−36 | Right collar p−34 |
|---:|---|---|
| 7,701,143,235,707 | composite (29 divides it) | **prime**, exact trial division |
| **8,756,029,566,527** | composite (31 divides it) | composite (11 divides it) |

The fifth center has residue 4,247 modulo 30,030, or (1,9) modulo (11,13). At this center the named small-prime wheel certifies only the right collar. The left has the factorization 31·37·7,633,853,153, illustrating why checking only the two smallest collar primes misses a valid pair. An independently implemented C++ scan agreed on the two prime cores and all wheel/sieve counts.

## Replay

Run this block with Node.js. All center integers and exact remainders are below 2^53. The powers in the compositeness filter use BigInt. The final trial divides by two, three and every possible divisor 6k±1 up to the square root.

```js
const B=[-30,-28,-24,-18,-16,-10,-6,-4,0,6,12];
const wrap=(x,p)=>(x%p+p)%p;
const primes=[];
for(let n=2;n<=997;n++){let ok=true;for(const p of primes){if(p*p>n)break;if(n%p===0){ok=false;break;}}if(ok)primes.push(n);}
const mask=p=>{const t=new Uint8Array(p);for(const b of B)t[wrap(-b,p)]=1;return t;};
let R=[47],M=210;for(const p of [11,13,17,19,23,29,31]){const S=[],bad=mask(p);for(let j=0;j<p;j++)for(const r of R)if(!bad[(r+j*M)%p])S.push(r+j*M);R=S;M*=p;}
const cut=2722857425027, end=8756029566527, T=primes.filter(p=>p>31).map(p=>[p,mask(p)]);
function witness(n,a){let d=n-1n,s=0,x=1n;while(d%2n===0n){s++;d/=2n;}while(d){if(d%2n)x=x*a%n;d/=2n;a=a*a%n;}if(x===1n||x===n-1n)return false;for(let j=1;j<s;j++){x=x*x%n;if(x===n-1n)return false;}return true;}
function trial(n){if(n%2===0)return n===2;if(n%3===0)return n===3;for(let d=5;d*d<=n;d+=6){if(n%d===0)return false;if((d+2)*(d+2)<=n&&n%(d+2)===0)return false;}return true;}
let visits=0,survive=0,strong=0,hit=null;const cores=[];
outer: for(let base=Math.floor(cut/M)*M;base<=end;base+=M){
 for(const r of R){
  let p=base+r;if(p<=cut)continue;if(p>end)break;
  visits++;let ok=true;
  for(const [q,m] of T)if(m[p%q]){ok=false;break;}
  if(!ok)continue;survive++;
  if(!B.every(b=>[2n,3n,5n].every(a=>!witness(BigInt(p+b),a))))continue;
  strong++;
  if(!B.every(b=>trial(p+b)))continue;
  const L=trial(p-36),R=trial(p-34); cores.push([p,L,R]);
  if(!L&&!R){hit=p;break outer;}
 }
}
if(R.length!==2177280||M!==200560490130||visits!==65495958||survive!==41103||
   strong!==2||hit!==end||
   JSON.stringify(cores)!=='[[7701143235707,false,true],[8756029566527,false,false]]')
 throw Error(JSON.stringify({M,visits,survive,strong,hit,cores}));
console.log({M,visits,survive,strong,cores,pair:[hit+6,hit+12]});
```
