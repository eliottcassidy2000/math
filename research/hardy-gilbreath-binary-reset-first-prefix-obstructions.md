# Where a fixed shallow binary reset first stops working

[Lagrange's 47-wheel certificate](https://github.com/eliottcassidy2000/math/blob/79149f3cb31bdf4cd6076f27e039676b154605a2/research/lagrange-gilbreath-wheel-47-sharp-binary-128-without-seed.md) gives a common binary row at 128 for the first 262,144 half-gaps. The deadline cannot simply be reused on longer prefixes: the true consecutive-prime tape itself breaks it. The first prefix that does is **325,225 half-gaps through prime 4,642,787**. Its last cell at depth 128 has height 2 or greater. The preceding prefix (through 4,642,741) has an entirely binary row at that depth.

| Prefix length | Last prime | First entirely binary row of the true tape |
|---:|---:|---:|
| 262,144 | 3,681,151 | 112 |
| 524,288 | 7,754,113 | 134 |
| 1,048,576 | 16,290,089 | 146 |

At 524,288 gaps, the last two nonbinary cells at depth 133 both have height 2. The leftmost of them is index 515,907 with its raw cone bounded by primes 7,621,249 and 7,623,457. At 1,048,576 gaps the unique nonbinary cell at 145 is index 733,575, also height 2. These are actual-gap benchmarks, not coarse-completion certificates. A fixed-depth row on a shorter prefix is literally the initial segment of the same row on a longer prefix, which makes the first failing prefix exact, not a sampled counterexample.

The permanent binary property makes checking the row before each listed reset sufficient for minimality: a binary row can never develop a nonbinary entry. The goal for renewal is now to explain which exact cones create the lone late nonbinary cells, and to certify the next deadlines without revealing the exact gaps.

```js
const N=1048576,S=new Uint8Array(17000000),p=[];
for(let v=2;v<S.length&&p.length<N+2;v++)if(!S[v]){
 p.push(v);for(let j=v*v;j<S.length;j+=v)S[j]=1;
}
if(p.length!==N+2)throw Error("sieve");
let row=Uint8Array.from(p.slice(2),(x,i)=>(x-p[i+1])/2);
const size=[262144,524288,1048576],hit=[],first=(v,n)=>v.subarray(0,n).findIndex(x=>x>1);
let cut;
for(let r=0;r<=146;r++){
 if(r===128){const i=first(row,row.length);cut=[i+r+1,p[i+r+2],row[i]];}
 for(const n of size)if(!hit.some(a=>a[0]===n)&&first(row,n-r)<0)hit.push([n,p[n+1],r]);
 if(r<146)row=row.slice(1).map((x,i)=>Math.abs(x-row[i]));
}
if(JSON.stringify(hit)!=="[[262144,3681151,112],[524288,7754113,134],[1048576,16290089,146]]"||
   cut[0]!==325225||cut[1]!==4642787||cut[2]<2)throw Error([hit,cut]);
console.log({hit,cut});
```
