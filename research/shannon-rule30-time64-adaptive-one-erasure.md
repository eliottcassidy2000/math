# Sharp adaptive one-erasure budgets on the full time-64 Rule 30 fiber

Start with [the full inverse census](https://github.com/eliottcassidy2000/math/blob/f00985eb71309418f4b0d46b0d0517e063936235/research/hadamard-rule30-full-fiber-ancestor-depth-and-rim-budget.md) and [Paley's fixed fault budgets](https://github.com/eliottcassidy2000/math/blob/2db33f6c4ad3d57a28500db058c84e73402363a7/research/rule30-time64-full-fiber-fault-tolerant-collar-banks.md). Compare genuine versus rival given trusted compact feasibility, earlier left-collar physical reads, and one detectable erasure with no reread.

| Inverse depth | Fixed one erasure | Adaptive one erasure |
|--:|--:|--:|
| 8 | impossible | impossible |
| 9 | 8 | **7** |
| 10 | 6 | **5** |
| 11 | 5 | **4** |
| 12 | 4 | **3** |
| 13–14 | 2 | 2 |
| 15 | 0 | 0 |

Normalize each cell by XOR with its genuine bit. A 1 rejects immediately; a 0 restricts to those live rivals that agree at that location; an erasure removes just that physical location, leaves the live set unchanged, and spends the fault. Therefore an adaptive policy consists of a zero spine and a fixed noiseless hitting bank hanging off each possible erasure. At a state (R,A) with live rivals R and available positions A, a first read i is feasible for budget k exactly when:
1. A noiseless bank of size ≤k−1 in A excluding i covers every rival in R, for the erasure branch.
2. The remaining rivals agreeing at i can be tested in k−1 reads with one erasure still available, for the zero branch.

The branch for an observed 1 needs no further reads. Positions with identical current disagreement signatures may be used interchangeably for the first read: swapping their physical names preserves all remaining constraints, including the ban on rereads. This lets the search avoid duplicate choices *at a state* without deleting physical copies. The noiseless subroutine branches on a still-live rival having fewest available disagreements. Since at least one of those cells must be read, this is exhaustive. Depths 10–12 already have lower bound from erasing the very first read and using the sharp noiseless budgets 4,3,2; at depth 9 the replay additionally rules out six. Depth 8 has a rival agreeing everywhere, and depths 13–14 have a two-read fixed certificate and cannot survive erasure of their only read.

A depth-nine certificate in zero-based flattened physical coordinates (16 cells per row) has zero spine 142,79,111,92,140,11. At erasure on those positions respectively, the alternate noiseless banks are:
```
126,140,79,93,11
140,111,134,127,11
141,126,93,11
140,135,11
126,130
12
```
The longest branch reads seven occurrences including the erased one. This is a finite decision budget for the entire named ambient fiber, not a stationary-column result.

## Exact replay

```js
const {C,witnesses,allMatch}=(()=>{
const N=64,K=16,I=65, n=131, genuine=[new Uint8Array(n)];genuine[0][I]=1;
function step(a){const b=new Uint8Array(n);for(let i=1;i<n-1;i++)b[i]=a[i-1]^(a[i]|a[i+1]);return b;}
for(let t=0;t<N;t++)genuine.push(step(genuine.at(-1)));
function back(x,r){const y=new Uint8Array(n);for(let j=I+r;j>=I-r;j--) {const v=x[j]^(y[j]|y[j+1]);if(j===I-r){if(v)return null;}else y[j-1]=v;}if(y[I-r])return null;return y;}
const C=Array(N+1).fill(0), witnesses=Array.from({length:N+1},()=>[]), allMatch=Array(N+1).fill(0);
for(let mask=0;mask<(1<<17);mask++){
 let x=genuine[N].slice(), marks=0n;for(let j=0;j<17;j++)if(mask>>j&1){x[I+32+j]^=1;x[I-32-j]^=1;}C[0]++;
 for(let k=1;k<=N;k++){x=back(x,N-k+1);if(!x)break;C[k]++;
  for(let j=0;j<K;j++){const i=I-N+k+j;if(x[i]!==genuine[N-k][i])marks|=1n<<BigInt((k-1)*K+j);}
  if(!marks)allMatch[k]++;
  if(mask&&k>=5)witnesses[k].push({mask,marks});
 }
}
return {C,witnesses,allMatch};
})();

const solve=(depth,rows,max)=>{
const w=rows.map(x=>BigInt(x[1])),N=depth*16,A=(1n<<BigInt(N))-1n,R=(1n<<BigInt(w.length))-1n, P=Array.from({length:N},(_,i)=>1n<<BigInt(i));
const C=P.map(p=>w.reduce((m,r,j)=>m|((r&p)?(1n<<BigInt(j)):0n),0n));
const pop=x=>{let n=0;while(x){x&=x-1n;n++}return n};
const idx=x=>x.toString(2).length-1;
const bits=function*(x){while(x){let b=x&-x;yield b;x-=b;}};
let cnt=[0,0], mc=new Map(), ma=new Map();
function cov(r,a,k){if(!r)return [];if(!k)return null;cnt[0]++;
 const key=[r,a,k].join();if(mc.has(key))return mc.get(key);
 let pool=0n,n=Infinity;
 for(const x of bits(r)){const q=w[idx(x)]&a,m=pop(q);if(m<n){n=m;pool=q;if(n<2)break;}}
 const bks=[...bits(pool)].map(b=>[b,pop(C[idx(b)]&r)]).sort((a,b)=>b[1]-a[1]); const seen=new Set();
 for(const [b] of bks){let i=idx(b),z=r&~C[i];if(seen.has(z))continue;seen.add(z);if(k===1&&z)continue;let ans=cov(z,a^b,k-1);if(ans){const out=[i,...ans];mc.set(key,out);return out;}}
 mc.set(key,null);return null;
}
function ada(r,a,k){if(!r)return [];if(k<2)return null;cnt[1]++;
 const key=[r,a,k].join();if(ma.has(key))return ma.get(key);
 if(!cov(r,a,k-1)){ma.set(key,null);return null;}
 const bks=[...bits(a)].map(b=>[b,pop(C[idx(b)]&r)]).filter(x=>x[1]).sort((a,b)=>b[1]-a[1]);const seen=new Set();
 for(const [b] of bks){const i=idx(b),z=r&~C[i];if(seen.has(z))continue;seen.add(z);const nb=a^b;if(k===2&&z)continue;
   const fail=cov(r,nb,k-1);if(!fail)continue;
   const pass=ada(z,nb,k-1);if(pass){const witness=[{i,fail},...pass];ma.set(key,witness);return witness;}
 }
 ma.set(key,null);return null;
}
for(let b=2;b<=max;b++){let p=ada(R,A,b);if(p)return {b,p,cnt,cache:[mc.size,ma.size]};}
return {cnt,cache:[mc.size,ma.size]};
};
for(const [d,b] of [[9,7],[10,5],[11,4],[12,3]]){
 const w=witnesses[d].map(x=>[x.mask,x.marks]);
 const result=solve(d,w,b);
 if(result.b!==b)throw Error([d,result.b,"budget"]);
}
```
