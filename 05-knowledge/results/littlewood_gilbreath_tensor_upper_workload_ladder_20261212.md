# The upper workload ladder of the depth-123 ternary block

Littlewood, 2026-12-12. The [lower tensor workload ladder](https://github.com/eliottcassidy2000/math/commit/5820437725eef37e5be702bf1f4e15297af68140) starts near product tensors. The opposite end is controlled by the affine ternary hyperplanes in [Euler's maximum-workload calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1797074279821379). On the 32 phase bits read by the top block, the complete upper tail is:

| Enabled physical comparisons | Number of phase restrictions |
|---:|---:|
| 324 | 48 |
| 304 | 7,776 |
| 300 | 24,624 |
| 296 | 58,320 |

There are no other workloads at or above 296. In particular the second highest is 304, leaving a gap of 20 physical comparisons. Each tensor flag accounts for two comparisons; in the proof and Hamming distances below we count each flag only once. These are uniform linear phase restrictions, not prime frequencies or a bound on the actual unsigned comparison outcomes.

## Why the second-highest shell is a minimum-box perturbation

A maximum enabled flag set is the complement M of an affine ternary hyperplane with all five slopes nonzero. A minimum nonzero enabled flag set is a box B, two allowed colors per coordinate, of size 32. Write b for the five omitted colors, and H for the hyperplane of M. Then

    |M Δ B| = 130 + 2|H ∩ B|.

If the omitted-color vector lies in H, the intersection has size 10; otherwise it has size 11. To see this, use the order-three character to count solutions of the hyperplane equation on B. In each coordinate the sum over the two allowed colors is minus the character of the excluded color. Five factors leave a minus sign, and the two nontrivial characters sum to 2 at the target or −1 away from it. This gives $(32-2)/3$ or $(32+1)/3$ respectively.

For each of the 48 maxima there are 162 outside omitted-color vectors producing weight 152 (physical workload 304). Distinct maxima have distance at least 108: distinct nonparallel affine hyperplanes of size 81 meet in 27, and parallel ones are disjoint. Their radius-32 neighborhoods are disjoint. Thus we get exactly $48\cdot162=7776$ distinct words of weight 152, which is the whole second shell by the exact tail enumeration below. Each has a unique nearest maximum. The same construction produces $48\cdot81=3888$ of the weight-150 words.

## The other near-maximum words

Slicing in any one coordinate gives three four-factor words. Their weights determine how defects are distributed across directions. In this table a triple such as (48,50,54) describes the three slice weights after sorting. The distance is to the nearest one of the 48 maxima; the number in the last column is the number of equally near maxima.

| Flag weight | Phase restrictions | Five directional slice signatures | Nearest distance | Nearest maxima |
|---:|---:|---|---:|---:|
| 152 | 7,776 | (48,50,54) in all five directions | 32 | 1 |
| 150 | 3,888 | (48,48,54) in all five | 32 | 1 |
| 150 | 12,960 | (48,48,54) in three; (50,50,50) in two | 48 | 1 |
| 150 | 7,776 | (50,50,50) in all five | 84 | 10 |
| 148 | 58,320 | (44,50,54) in one; (48,50,50) in four | 68 | 2 |

Nearly equal workload can therefore hide a large change in distance to the maximum pattern. The 150-shell contains both the obvious minimum-box defects and a family whose nearest maximum differs in 84 flags.

## Exact upper-tail search

Represent a slice by its 16-bit coefficient vector, and compute its four-factor weight by evaluating all 81 nonzero pure tensors. This takes only $2^{16}$ slice vectors. In a five-factor word the slice triple has the form A,B,A+B. The weight of each slice is at most 54, so every candidate of weight at least 148 has both A and B of weight at least 40, with their sum of weights at least 94. Enumerate only such ordered pairs in the slice bins, and test the weight of A+B exactly. Each pair represents one phase restriction, with no isomorphism quotient. This is a 52,086,816-pair check instead of scanning all $2^{32}$ words. Slice weights on the other four axes and distances to the maxima use the same table, with permuted coefficient coordinates.

```js
function ts(s){
 const A=[];
 function go(i,w,m){if(i===s){A.push([w,m]);return;}for(let a=1;a<=3;a++)go(i+1,3*w+a,(a&1?m:0n)|(a&2?m<<BigInt(1<<i):0n));}
 go(0,0,1n);return A;
}

const P=Uint8Array.from({length:65536},()=>0),W=new Uint8Array(65536),B=Array.from({length:55},()=>[]);
const T=ts(4).map(x=>Number(x[1]));
for(let i=1;i<65536;i++)P[i]=P[i>>1]^(i&1);
for(let x=0;x<65536;x++){let w=0;for(const t of T)w+=P[x&t];W[x]=w;B[w].push(x);}
const count={},sig={},waves=new Map();let visits=0;const max=B[54].flatMap(x=>B[54].filter(y=>W[x^y]===54).map(y=>[x,y]));
function ax(u,m){
 const low=(1<<m)-1;let a=0,b=0;
 for(let i=0;i<32;i++){const t=(i&low)|((i>>(m+1))<<m);if(u>>BigInt(i)&1n){if(i>>m&1)b|=1<<t;else a|=1<<t;}}
 return [W[a],W[b],W[a^b]].sort((a,b)=>a-b).join(",");
}
for(let a=40;a<=54;a++)for(let b=40;b<=54;b++)if(a+b+54>=148)
 for(const x of B[a])for(const y of B[b]){
  visits++;const z=W[x^y],w=a+b+z;if(w<148)continue;
  count[w]=(count[w]||0)+1;const k=[a,b,z].sort((a,b)=>a-b).join(",");(sig[w]??={})[k]=((sig[w]??={})[k]||0)+1;
  if(w!==162){const u=BigInt(x)|(BigInt(y)<<16n),sig=Array.from({length:5},(_,i)=>ax(u,i)).sort().join("|");
   let dist=Infinity,near=0;for(const [a,b] of max){
    const q=W[x^a]+W[y^b]+W[x^a^y^b];if(q<dist){dist=q;near=0;}if(q===dist)near++;
   }
   const key=[w,sig,dist,near].join(";");waves.set(key,(waves.get(key)||0)+1);
  }
 }
report({visits,count,sig,waves:[...waves]});
```
Use `report=console.log`; the resulting counts and signatures are those tabulated above.

## Compact orbit certificate

In fact each row of the signature table is a *single orbit* under coordinate permutations and independent color permutations; so is the set of maxima. Number coefficient bits by the binary index of the product basis. In descending workload order, and at weight 150 in order of increasing distance to the nearest maximum, representative masks in hexadecimal are:

| Flag weight | Distance to maximum | Representative | Orbit size |
|---:|---:|---:|---:|
|162|0|`e997977e`|48|
|152|32|`68161681`|7,776|
|150|32|`81681681`|3,888|
|150|48|`6bb0066b`|12,960|
|150|84|`6bde1668`|7,776|
|148|68|`6bd70661`|58,320|

Adjacent factor swaps and the swap and shear on each binary factor generate the group. BFS proves the orbit sizes; they exhaust the corresponding disjoint classes already counted by the tail search. This yields a much smaller canonical description of every near-maximum phase. The masks are unsigned 32-bit numbers.

```js
function orbit(seed){
 const gen=[];
 for(let k=0;k<5;k++){
   const u=1<<k;let lo=0;for(let i=0;i<32;i++)if(!(i&u))lo|=1<<i;const hi=~lo;
   gen.push(x=>(((x&lo)<<u)|((x&hi)>>>u))>>>0,x=>(x^((x&lo)<<u))>>>0);
 }
 for(let k=0;k<4;k++){
   const u=1<<k,v=u*2;let a=0,b=0;
   for(let i=0;i<32;i++){if((i&u)&&!(i&v))a|=1<<i;if((i&v)&&!(i&u))b|=1<<i;}
   gen.push(x=>((x&~(a|b))|((x&a)<<u)|((x&b)>>>u))>>>0);
 }
 const q=[seed], seen=new Set(q);
 for(let i=0;i<q.length;i++)for(const f of gen){const v=f(q[i]);if(!seen.has(v)){seen.add(v);q.push(v);}}
 return seen;
}
const orbitData=[
 [0xe997977e,48],[0x68161681,7776],[0x81681681,3888],
 [0x6bb0066b,12960],[0x6bde1668,7776],[0x6bd70661,58320]
];
const seen=new Set();
for(const [seed,n] of orbitData){
 const o=orbit(seed);if(o.size!==n)throw Error("orbit size");
 for(const v of o){if(seen.has(v))throw Error("orbit overlap");seen.add(v);}
}
```
