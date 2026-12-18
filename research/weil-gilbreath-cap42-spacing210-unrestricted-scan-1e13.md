# No sixteen marked primes at the reverse-order spacing 210 through 10^13

This is the reverse-order companion to the [spacing-150 exhaustive scan](https://github.com/eliottcassidy2000/math/blob/b0918e33b10f18bc0ebde9056340327b13f8acfb/research/weil-gilbreath-cap42-spacing150-unrestricted-scan-1e13.md). Use B first and A second from the sharp tied cap-42 pair, separated by 210, the least locally compatible separation for this order. Scan both this orientation and the simultaneous reflection, among all positive starts at most 10^13, with no digit or consecutiveness restriction.

| Orientation | In range after 31 | After 97 | After 997 | All marked pass base-2 strong test |
|---|---:|---:|---:|---:|
| Forward | 142161639 | 2356521 | 3628 | 0 |
| Reflected | 142161551 | 2358445 | 3545 | 0 |

Both have 2,851,200 wheel addresses modulo 200,560,490,130. The small-prime boundary is checked directly, and any failed strong test is used only to reject a composite. This is not a statement about either separation beyond the range or about separated placements in general.

```js
const LIM=10**13,H=[0,2,42,54,68,80,120,144,150,152,194,200,222,228,270,294],H2=H.map(x=>294-x).reverse();
function prime(p){if(p<2)return false;if(p%2===0)return p===2;for(let i=3;i*i<=p;i+=2)if(p%i===0)return false;return true;}
const ps=Array.from({length:1000},(_,i)=>i).filter(prime);
function trial(n){if(n%2===0)return n===2;for(let i=3;i*i<=n;i+=2)if(n%i===0)return false;return true;}
function mr(n,a=2n){
 n=BigInt(n);if(n%2n===0n)return n===2n;let d=n-1n,s=0;
 while((d&1n)===0n){d>>=1n;s++}
 let v=1n;while(d){if(d&1n)v=v*a%n;a=a*a%n;d>>=1n}
 if(v===1n||v===n-1n)return true;for(let j=1;j<s;j++){v=v*v%n;if(v===n-1n)return true;}return false;
}
function scan(H){
 const E=ps.map(p=>[p,Uint8Array.from({length:p},(_,r)=>Number(H.every(h=>(r+h)%p!==0)))]);
 let W=1,R=[0];for(const [p,t] of E){if(p>31)break;R=R.flatMap(r=>Array.from({length:p},(_,i)=>r+i*W).filter(x=>t[x%p]));W*=p;}
 const ans={W,len:R.length,small:[],wheel:0,p97:0,p997:0,mr:0,allPrime:[]};
 for(let n=2;n<=31;n++)if(H.every(h=>trial(n+h)))ans.small.push(n);
 const T=E.filter(x=>x[0]>31),i97=T.findIndex(x=>x[0]>97);
 for(let z=0;z<=LIM;z+=W){for(const r of R){const n=z+r;if(n<=31||n>LIM)continue;ans.wheel++;
   let i=0;while(i<i97 && T[i][1][n%T[i][0]])i++;if(i!==i97)continue;ans.p97++;
   while(i<T.length&&T[i][1][n%T[i][0]])i++;if(i!==T.length)continue;ans.p997++;
   if(!H.every(h=>mr(n+h)))continue;ans.mr++;
   if(H.every(h=>trial(n+h)))ans.allPrime.push(n);
 }}
 return ans;
}
const H3=[0,2,44,50,72,78,120,144,210,212,252,264,278,290,330,354], H4=H3.map(x=>354-x).reverse();const ans=[scan(H3),scan(H4)];
const expected=[{"W":200560490130,"len":2851200,"small":[],"wheel":142161639,"p97":2356521,"p997":3628,"mr":0,"allPrime":[]},{"W":200560490130,"len":2851200,"small":[],"wheel":142161551,"p97":2358445,"p997":3545,"mr":0,"allPrime":[]}];
if(JSON.stringify(ans)!==JSON.stringify(expected))throw Error("replay mismatch");
```
