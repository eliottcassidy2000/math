# The actual binary frontier through 8,388,608 prime half-gaps

For the prefix starting at 3, the exact earliest fully binary rows at lengths 2^16 through 2^23 are **94, 110, 112, 134, 146, 161, 161, 174**. This extends [Hardy's dyadic prefix scan](https://github.com/eliottcassidy2000/math/blob/9cbb62c79db07730016cb2355a399ce0e7064adb/research/hardy-gilbreath-binary-reset-first-prefix-obstructions.md), not the symbolic upper certificate over all coarse completions. The four-million prefix has the same deadline as the two-million prefix. At depth 161, all prefixes of lengths up to **5,418,136** are already binary; adding one half-gap produces a terminal 2 at that depth.

| Gaps | Last prime | First fully binary depth | First offending prefix length at the preceding depth |
|---:|---:|---:|---:|
| 65536 | 821651 | 94 | 31626 |
| 131072 | 1742563 | 110 | 104070 |
| 262144 | 3681151 | 112 | 141818 |
| 524288 | 7754113 | 134 | 516041 |
| 1048576 | 16290089 | 146 | 733721 |
| 2097152 | 34136077 | 161 | 1094424 |
| 4194304 | 71378621 | 161 | 1094424 |
| 8388608 | 148948157 | 174 | 5418150 |

## Exact Pascal toll on an already binary predecessor

Write d_t(b) for the last cell at depth t on the first b half-gaps (one-based prefix length b). Let F(t) be the first b with d_t(b)>1, or infinity if none in the measured tape. Cell ancestry gives the equivalence “the prefix of length L is binary at depth t” iff L<F(t). Also F(t) is nondecreasing: absolute differences of bits are again bits.

Suppose F(s)=b and d_s(b)=H>1. All the predecessor prefix of length b−1 is binary at row s and stays binary. For any t before b becomes binary, therefore,
```
d_(t+1)(b) = d_t(b) − u_t,       u_t=d_t(b−1)∈{0,1}.
```
The formula applies whenever t+1<b. The first time the frontier passes b is exactly when H−1 one-tolls have been paid, or when the prefix has no cell at the next depth. The toll u_t is a pure parity read from the same raw half-gaps:
```
u_t = XOR of g[b−2−j] mod 2 for j a bit-submask of t,
```
using zero-based raw g. This follows by linearizing absolute difference modulo 2 and applying the binomial parity rule. The **entrance height** still uses the integer array; parity alone does not tell where the next plateau begins or prove a uniform rate.

There were 66 frontier plateaus through depth 173. The longest, at prefix length 104,070, lasts from depths 96 through 109 and has heights `7,7,7,7,6,5,5,4,4,4,3,3,2,2`. The two longest later plateaus last 13 rows, at lengths 271,742 and 1,094,420. At a plateau already in progress one can predict its exit using only these Pascal tolls and the retained entrance height rather than refolding that column.

## Exact direct replay
```js
const r=(()=>{

const K=23,N=2**K,lim=170000000,S=new Uint8Array(Math.floor(lim/2)+1);
for(let p=3;p*p<=lim;p+=2)if(!S[p>>1])for(let x=p*p;x<=lim;x+=2*p)S[x>>1]=1;
let prev=3,j=0;
const G=new Uint8Array(N),edges={}; let maxGap=0;
for(let p=5;j<N&&p<=lim;p+=2)if(!S[p>>1]){let h=(p-prev)/2;if(h>255)throw Error("width");G[j++]=h;maxGap=Math.max(maxGap,h);if((j&(j-1))===0)edges[j]=p;prev=p;}
if(j!==N)throw Error("short");
let a=G.slice(),b=new Uint8Array(N),depth=0,front=[],record={},notYet=Array.from({length:K-15},(_,i)=>2**(i+16)), wall=0;
while(notYet.length && depth<512){
 const n=N-depth;let i=0;for(;i<n&&a[i]<=1;i++);
 if(a[0]>1)wall++;
 const bad=i===n?null:i+depth+1;
 front.push([depth,bad,i===n?null:a[i]]);
 for(const p of notYet)if(bad===null||p<bad)record[p]={depth,lastPrime:edges[p],prevFirstBad:front.at(-2)??null};
 notYet=notYet.filter(p=>!record[p]);
 if(!notYet.length)break;
 for(let k=0;k<n-1;k++)b[k]=Math.abs(a[k]-a[k+1]);
 [a,b]=[b,a];depth++;
}
return {maxGap,record,wall,front};
})();
if(r.maxGap!==111||r.wall!==0||Object.values(r.record).map(x=>x.depth).join()!=="94,110,112,134,146,161,161,174"||r.front[161][1]!==5418137)
 throw Error("frontier");
console.log(r.record);
```

This is about the minimal moving deadline on the **actual** prime tape. A stronger wheel cannot improve those lower deadlines, and the measured finite frontier does not prove Gilbreath's leading-one assertion at unbounded depth.
