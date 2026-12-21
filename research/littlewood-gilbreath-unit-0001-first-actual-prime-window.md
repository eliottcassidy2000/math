# First unit-scale 0001 on genuine consecutive primes

[Shannon's literal ternary bank](https://github.com/eliottcassidy2000/math/blob/eb3247918e6498120a12ceb16c8adbe526ddac7b/research/shannon-gilbreath-actual-full-31-ternary-carrier-words.md) reports a unit-scale 0001 at 1,441,274,839. An exact exhaustive consecutive-prime scan up to the reported window's endpoint now proves it is the **first**. The half-gaps are 15,15,15,15,14; every one of the six sites is prime and every intervening integer is composite. There is no increasing-sign mate (M,M,M,M,M+1) up to that endpoint.

This question differs from merely classifying the local ternary language. Exact 0001 at unit scale is precisely four equal consecutive half-gaps followed by one differing by 1, with no magnitude folding or choice of scale. The reverse word 1000 is asymmetric in the actual finite prime census: four hits already occur before 10^9:

| Root | End | Half-gaps |
|---:|---:|---|
| 121174783 | 121174931 | 14,15,15,15,15 |
| 494985913 | 494986061 | 14,15,15,15,15 |
| 604948549 | 604948697 | 14,15,15,15,15 |
| 868965241 | 868965389 | 14,15,15,15,15 |

No further reverse or increasing-sign entry occurs by the 0001 witness endpoint. All five windows have common drift M=15. For such a five-prime arithmetic core above 5, M must be a multiple of 15: otherwise the first five arithmetic sites cover all residues mod3 or mod5. This elementary wheel restriction isn't sufficient for adjacency, which is checked globally here. A block starting with prime 2 cannot contribute: its first gap is odd and the subsequent gaps even, whereas all five gaps of either candidate word have the same (even) parity in unnormalized prime units.

## Independent trial-divisor checks and full sieve

The segmented sieve streams all odd primes through the endpoint, retaining a six-prime sliding window across segment boundaries. We split the upper run with a 9,999-integer overlap across the 10^9 cutoff. There are explicit primes in the overlap and no issue cutting any of these six-prime windows: if a window crosses 10^9 but starts before the overlap, it would contain every prime in the overlap, while the overlap holds more than six primes. The replay checks that last fact independently. The prefix ends at 10^9, and any even upper cutoff is harmless since all eligible endpoints are odd.

```js
function scan(N,start=3){
const small=new Uint8Array(1+Math.floor(Math.sqrt(N))),pr=[];
for(let p=3;p<small.length;p+=2)if(!small[p]){pr.push(p);for(let j=p*p;j<small.length;j+=2*p)small[j]=1;}
const out=[[],[],[],[]];let windows=0,eligible=0;const q=new Int32Array(6);let n=0,span=8e6;
for(let lo=start;lo<=N;lo+=span){
 const hi=Math.min(N,lo+span-1),a=new Uint8Array(((hi-lo)>>1)+1);
 for(let p of pr){if(p*p>hi)break;let j=Math.max(p*p,Math.ceil(lo/p)*p);if(!(j&1))j+=p;for(let z=(j-lo)>>1;z<a.length;z+=p)a[z]=1;}
 for(let j=0;j<a.length;j++)if(a[j]===0){q[n%6]=lo+2*j;n++;if(n<6)continue;windows++;
 const x=q[n%6], y=q[(n+1)%6], u=q[(n+2)%6],v=q[(n+3)%6],w=q[(n+4)%6], z=q[(n+5)%6];
 const A=y-x,B=u-y,C=v-u,D=w-v,E=z-w;
 if(B!==C||B!==D)continue;
 if(A===B||E===B)eligible++;
 if(A===B&&Math.abs(E-B)===2)out[E>B?0:1].push([x,z,B/2,[x,y,u,v,w,z]]);
 if(E===B&&Math.abs(A-B)===2)out[A>B?2:3].push([x,z,B/2,[x,y,u,v,w,z]]);
 }
}
return {N,n,windows,eligible,out};}
const a=scan(1000000000),b=scan(1441274987,999990001);
if(JSON.stringify(a)!=="{\"N\":1000000000,\"n\":50847533,\"windows\":50847528,\"eligible\":169,\"out\":[[],[],[],[[121174783,121174931,15,[121174783,121174811,121174841,121174871,121174901,121174931]],[494985913,494986061,15,[494985913,494985941,494985971,494986001,494986031,494986061]],[604948549,604948697,15,[604948549,604948577,604948607,604948637,604948667,604948697]],[868965241,868965389,15,[868965241,868965269,868965299,868965329,868965359,868965389]]]]}"||JSON.stringify(b)!=="{\"N\":1441274987,\"n\":21096684,\"windows\":21096679,\"eligible\":63,\"out\":[[],[[1441274839,1441274987,15,[1441274839,1441274869,1441274899,1441274929,1441274959,1441274987]]],[],[]]}")throw Error("census");
function prime(x){for(let p=2;p*p<=x;p++)if(x%p===0)return false;return x>1;}
let overlap=0;for(let x=999990001;x<=1000000000;x+=2)if(prime(x))overlap++;
if(overlap<=6)throw Error("overlap");
for(const [root,end,M,p] of a.out.concat(b.out).flat()){
 let v=Array.from({length:end-root+1},(_,i)=>root+i).filter(prime);
 if(v.join()!==p.join()||M!==15)throw Error("trial replay");
}
```
