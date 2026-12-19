# Delayed complement mergers on periodic Rule 30 rings

[Euler's named higher-block check](https://github.com/eliottcassidy2000/math/blob/c58238093dc823db0cfb6b349a9b6929d5032be1/research/rule30-merge-scc-higher-block-through-eleven.md) shows the largest early merge component through time eleven is an unchanged language in larger windows. That does **not** bound the time needed by every pair that eventually merges. A direct whole-ring census proves that complementary bi-infinite periodic rows of spatial period 23 can first merge at step **4208**, and this is the sharp maximum at all spatial periods at most 23.

| Ring length | Number of eventual merging unordered complement pairs | Latest first merger |
|---|---:|---:|
| 1,2,4,5,7,8,11,17 | 1 each | 1 each |
| 3,9 | 4 each | 3 each |
| 6 | 31 | 10 |
| 10 | 11 | 5 |
| 12 | 55 | 13 |
| 13 | 14 | 3 |
| 14 | 29 | 57 |
| 15 | 49 | 303 |
| 16 | 65 | 63 |
| 18 | 112 | 724 |
| 19 | 571 | 1142 |
| 20 | 1331 | 1012 |
| 21 | 172 | 3507 |
| 22 | 287 | 4169 |
| 23 | 70 | 4208 |

At 23, all nonconstant inputs have least spatial period 23. There are exactly three nonconstant merging rotation orbits of unordered complement pairs, with first merger times **3, 1011, 4208**; each has 23 members. Rotation stabilizing an unordered complement pair cannot exchange its sheets at odd length. A latest witness is the periodic extension of the word 00001101011011010111011 (written from high bit down, left input taken from the previous bit index). Reversing spatial convention reverses the word. The first length admitting a first merge past time eleven is twelve.

## Finite exact algorithm

Build the map A on all 2^n states, with wrapped left and right shifts. In a functional graph on 2^n states, after 2^n steps every image is on a cycle, and the map restricts to a permutation of the cyclic vertices. Hence a pair merges eventually iff its two images under A^(2^n) agree. Form that map by n squarings, then walk each surviving pair from time zero to its first equality. One representative x<2^(n−1) indexes every unordered complement pair. This establishes exhaustion without choosing an arbitrary time cap. Runtime O(n2^n + sum of first merger times over surviving pairs), RAM O(2^n). No empirical randomness assumption enters.
```js
const run=(n)=>{const m=(1<<n)-1, size=m+1, a=new Uint32Array(size);
for(let x=0;x<size;x++){const l=((x<<1)&m)|(x>>>(n-1)),r=(x>>>1)|((x&1)<<(n-1));a[x]=l^(x|r);}
let f=a,g=new Uint32Array(size), worst=0, witness=0, counts={}, pairs=0;
for(let i=0;i<n;i++){for(let j=0;j<size;j++)g[j]=f[f[j]];if(f===a)f=g,g=new Uint32Array(size);else{const t=f;f=g;g=t}}
for(let x=0;x<size/2;x++)if(f[x]===f[x^m]){let u=x,v=x^m,k=0;++pairs;while(u!==v){u=a[u];v=a[v];k++;}counts[k]=(counts[k]??0)+1;if(k>worst){worst=k;witness=x;}}
return {n,pairs,worst,witness: witness.toString(2).padStart(n,"0"),counts};};
for(let n=1;n<=23;n++)console.log(run(n));
```

An adjacent [long-join Collatz construction](https://github.com/eliottcassidy2000/math) uses the same distinction between a first join and a later observation of equality, but here the finite functional graph allows exhaustive classification. The relevant [marked-edge versus global register](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md), [guards at a fixed address](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/2026-12-12-shannon-marked-reads-and-common-witnesses.md), and [finite versus persistent periods](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/hardy-cross-session-index.md) all warn against interpreting this as growth of the largest merge entropy: a new periodic orbit contributes zero entropy. Nor do finite-ring complements imply a conclusion about the single black seed on the infinite line.
