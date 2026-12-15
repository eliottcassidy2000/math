# Two genuine cap-three continuations with identical centered masks

Use the unanchored prime half-gap triangle: seed h_(0,i)=(p_(i+1)−p_i)/2 for odd consecutive primes, and h_(t+1,i)=|h_(t,i+1)−h_(t,i)|. The centered screens below are the standard range bound and centered 2-adic congruence on each source window. At depth four take three consecutive cells as a seed, then fold twice.

| Prime block (all consecutive) | Actual depth-4 seed | Next row | Apex |
|---|---|---|---|
| 389,397,401,409,419,421,431,433 | (1,1,3) | (0,2) | 2 |
| 971,977,983,991,997,1009,1013,1019 | (1,1,1) | (0,0) | 0 |

In both triangles the three depth-4 masks are {1,3}; both child masks and the apex mask are {0,2,4}. Thus the entire screened cone has the same masks; its supplied seed cap is genuinely three without clipping any seed mask. All ordinary parities agree everywhere, including both child parities and the apex parity. Both displayed continuations actually occur in consecutive primes, not just as synthetic feasible fills. This extends the question raised by the [389 zero-middle seam](https://github.com/eliottcassidy2000/math/blob/c73df7d50f17b7edf1ae1071c1f9fae2c48f697f/research/gilbreath-zero-middle-one-bit-certificate-389-431.md): this cone starts two depths later and need not have the same conditional output.

For any fully odd cap-three seed write a_i=1+2e_i. After one step its entries are twice the binary first differences of e, and after every positive depth they are twice the appropriate Pascal XORs of e. At depth two the exact height is 2(e_0 XOR e_2): the middle high bit cancels. The named endpoint high-bit XOR separates these two prime histories. Ordinary parity does not. This is a local obstruction to determining the apex from the masks plus ordinary parity, not a statement about the anchored Gilbreath wall.

## Stronger witness: the actual endpoint heights agree

At depth two the consecutive blocks (3049,3061,3067,3079,3083,3089) and (10303,10313,10321,10331,10333,10337) have seeds (0,1,3) and (0,3,3). Both have the same triangle masks (({0},{1,3},{1,3}), ({1,3},{0,2,4}), ({1,3})). The common actual endpoints are 0 and 3 and the common seed parity is (0,1,1). Changing only the middle height gives actual child rows (1,2) and (3,0), so the actual apex changes from **1 to 3**. In the family (0,b,3) with b in {1,3} the apex is |2b−3|=b; the middle high bit alone separates the two. This is an actual prime instance of odd-apex sensitivity.

For reproducibility, on each source interval of depth t use G=gcd of differences from its first half-gap and the maximum minus minimum as range. If G=0 its positive-depth screen is {0}. Otherwise the bottom parity after normalizing by G is the Pascal XOR of the normalized centered inputs. Equivalently XOR original inputs at offsets that are submasks of t and inspect its bit of value 2^v₂(G); the common centering term cancels because t>0. The output class is 0 or G modulo 2G. The search below finds these witnesses and checks the actual fold values directly.

```js
const N=100000, mark=new Uint8Array(N), primes=[];
for(let j=2;j<N;j++)if(!mark[j]){if(j>2)primes.push(j);for(let k=j*j;k<N;k+=j)mark[k]=1}
const z=primes.slice(1).map((p,i)=>(p-primes[i])/2);
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
function S(t,i){let a=z.slice(i,i+t+1),G=a.reduce((g,v)=>gcd(g,v-a[0]),0),b=a.reduce((u,v,j)=>(j&t)===j?u^v:u,0);if(!G)return [0];let ret=[];for(let v=(b&(G&-G))?G:0;v<=Math.max(...a)-Math.min(...a);v+=2*G)ret.push(v);return ret}
let row=z;for(let t=0;t<=24;t++){if(t>0&&t<15){for(let n=3;n<=7;n++){const seen=new Map();let witnesses;for(let i=0;i<=row.length-n;i++){
const v=row.slice(i,i+n);if(v.some(x=>x>3||x%2===0))continue;
const masks=Array.from({length:n},(_,j)=>Array.from({length:n-j},(_,k)=>S(t+j,i+k))); if(masks[0].some(A=>A.at(-1)>3))continue; const cp=JSON.stringify(masks);
let u=v;while(u.length>1)u=u.slice(1).map((h,j)=>Math.abs(h-u[j]));let a={i,p:primes.slice(i,i+t+n+1),v,end:u[0],masks};
let prior=seen.get(cp);if(prior&&prior.end!==a.end){witnesses=[prior,a];break}seen.set(cp,a);
}if(witnesses){console.log(JSON.stringify({t,n,witnesses}));break}}}row=row.slice(1).map((h,j)=>Math.abs(h-row[j]))}
```
