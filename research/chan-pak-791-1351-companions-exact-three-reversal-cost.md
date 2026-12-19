# The sevenfold companions 791 and 1,351 each cost exactly three backward arcs

The [seven-shell witnesses](https://github.com/eliottcassidy2000/math/blob/97512804f1e1de4c0c2bcaf09cf0469eb2ea76ba/research/erdos-chan-pak-113-and-193-sevenfold-witnesses-sparse-count.md) realize 791=7·113 and 1,351=7·193 on compact boards with feedback-arc costs six and five. There are larger boards attaining these same two counts with **three** backward arcs:
    
- On 0,…,9 reverse (0,6), (0,9), (4,8) from the transitive order, giving **791** paths.
- On 0,…,12 reverse (0,6), (2,6), (6,12), giving **1,351** paths.

Direct subset DP verifies both counts and reachability checks verify both boards are strong. Three is optimal at every order. A realization with at most two backward arcs would compress to at most 4+floor(log₂ 1,351)=14 vertices under the [sparse compression theorem](https://github.com/eliottcassidy2000/math/blob/6f532e62ca4abca884e42a820a9ec90183d4cce0/research/gauss-chan-pak-sparse-reversal-compression-and-typical-lower-bound.md). The exact increasing-run sweep checks all 13,573 such orders and flip sets and finds neither count. The same sweep at cost exactly three, through thirteen vertices, puts the first possible orders at 10 and 13 respectively. It does not rule out smaller order at higher cost; indeed the earlier boards give that tradeoff. Combining with the smaller prime sides, the two pairs have globally optimal reversal budgets **(4,3)** and **(2,3)**. Multiplication by seven can therefore move the optimal budget in either direction, even without restricting to a common tail.

## Direct subset replay
```js
console.log((function(){function test(n,flips){const N=1<<n,A=Array.from({length:n},(_,i)=>(N-1)^((1<<(i+1))-1)),d=new Uint32Array(N*n);for(const [i,j] of flips){A[i]^=1<<j;A[j]^=1<<i;}const reached=A.map((_,i)=>{let u=1<<i,p=0;while(p!==u){p=u;for(let j=0;j<n;j++)if(u>>j&1)u|=A[j];}return u;});if(reached.some(u=>u!==N-1))throw Error("not strong");for(let i=0;i<n;i++)d[(1<<i)*n+i]=1;for(let s=1;s<N;s++)for(let z=s;z;z&=z-1){const i=31-Math.clz32(z&-z),v=d[s*n+i];if(v)for(let b=A[i]&~s;b;b&=b-1){const l=b&-b;d[(s|l)*n+31-Math.clz32(l)]+=v;}}return [...d.slice((N-1)*n)];}
const a=test(10,[[0,6],[0,9],[4,8]]),b=test(13,[[0,6],[2,6],[6,12]]);if(a.reduce((x,y)=>x+y)!==791||b.reduce((x,y)=>x+y)!==1351)throw Error("wrong count");
return {a,b};})());
```

## Sparse replay

Reuse the increasing-run counter from the [shell witness note](https://github.com/eliottcassidy2000/math/blob/97512804f1e1de4c0c2bcaf09cf0469eb2ea76ba/research/erdos-chan-pak-113-and-193-sevenfold-witnesses-sparse-count.md), with this driver after the definitions of `scan` and `sparse`:
```js
let seen=0,bad=0;const hits={};
for(let n=1;n<=14;n++)for(let k=0;k<=2;k++)scan(n,k,f=>{
  seen++;const h=sparse(n,f);if(h===791||h===1351)bad++;
});
for(let n=1;n<=13;n++)scan(n,3,f=>{
  const h=sparse(n,f);if((h===791||h===1351)&&!hits[h])hits[h]={n,E:f.slice()};
});
if(seen!==13573||bad||hits[791]?.n!==10||hits[1351]?.n!==13)throw Error("unexpected census");
console.log(hits);
```
