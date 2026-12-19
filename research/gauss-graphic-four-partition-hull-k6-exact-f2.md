# Exact four-partition hull at K6 over F2

For K_n, protecting sums of at most n−4 edge lines is equivalent to protecting partitions into four nonempty blocks. Each block is connected, so a four-partition uses a spanning forest of n−4 edges. For any finer component partition, coarsen it to four blocks at a time, retaining each chosen block as a singleton among the groups. These tests recover every original component sum. This also ensures injectivity as every singleton can be recovered. The full- and three-partition rungs are in [the preceding proof](https://github.com/eliottcassidy2000/math/blob/d36b1c893e30ee48253a1a148b67719871bbc3d5/research/erdos-graphic-three-partition-hull-exact-milner-cut-budget.md).

**Exact finite result.** In characteristic two over the field F2, with no original vertex coordinates required, K6 needs *13* coordinates to protect all two-edge joins. There is a 13-cut construction that works over **every** field. The lower bound here is for F2 itself; coordinates over other fields can take more than two values, so it is not asserted for them. For K5's four-partition rung, which is only individual edge lines, the same replay gives five.

Over F2, every linear functional on the sum-zero space is one cut modulo complement, or the zero functional. With a four-partition fixed, a useful cut is a union of its blocks; on their sum-zero quotient it reads a nonzero vector in F2^3. The bank must span that three-space. Equivalently, for each nonzero dual witness w it must meet the four useful cuts whose pairing with w is 1. This gives a 4-uniform hitting problem on 31 cut names. For K6 the 65 partitions give 455 constraints. Branch on the four members of one unhit constraint. A disjoint packing of remaining constraints is a sound residual lower bound, and the set of remaining constraints is determined by the selected cut names. The following exact replay returns the minimum and an attaining bank. Its three independent cuts in each partition work over any field: the corresponding 3x3 0/1 minor has odd determinant, and the only odd nonzero determinants of such a minor are ±1 (expand after subtracting one row, or enumerate the 512 binary matrices).

```js
function f(n){const N=(1<<n)-1,L=N>>1, hs=new Set,can=x=>Math.min(x,N^x);function rec(i,blocks){if(i===n){if(blocks.length!==4)return;let masks=[0];for(let j=1;j<4;j++)masks.push(...masks.map(x=>x^blocks[j]));for(let w=1;w<8;w++){let m=0;for(let j=1;j<8;j++){let x=j&w;x^=x>>1;x^=x>>2;if(x&1)m|=1<<(can(masks[j])-1);}hs.add(m>>>0);}return;}for(let j=0;j<blocks.length;j++){blocks[j]|=1<<i;rec(i+1,blocks);blocks[j]^=1<<i;}if(blocks.length<4)rec(i+1,[...blocks,1<<i]);}rec(0,[]);const E=[...hs], S=new Set;let best=L,win=0,work=0;
const pop=x=>{let i=0;for(;x;x=(x&(x-1))>>>0)i++;return i;};
function search(sel,E){work++;if(E.length===0){if(pop(sel)<best){best=pop(sel);win=sel;}return;}if(S.has(sel))return;S.add(sel);
const D=new Uint16Array(L);for(const m of E)for(let x=m;x;x=(x&(x-1))>>>0)D[31-Math.clz32(x&-x)]++;
let mask=0,score=-1,pack=0,used=0;
for(const m of E){let w=0;for(let x=m;x;x=(x&(x-1))>>>0)w+=D[31-Math.clz32(x&-x)];if(w>score){score=w;mask=m;}if(!(m&used)){used|=m;pack++;}}
if(pop(sel)+pack>=best)return;
const B=[];for(let x=mask;x;x=(x&(x-1))>>>0){let z=x&-x;B.push(z);}B.sort((a,b)=>D[31-Math.clz32(b)]-D[31-Math.clz32(a)]);
for(const b of B)search(sel|b,E.filter(m=>!(m&b)));
}
search(0,E);return {n,h:E.length,best,win:Array.from({length:L},(_,i)=>i+1).filter(i=>win>>(i-1)&1),work};
}
const a=f(5),b=f(6);
if(a.best!==5||b.h!==455||b.best!==13)throw Error(JSON.stringify({a,b}));
console.log(b);
```

**All-order upper bound for the same rung.** For n>=6 keep every cut except rooted subsets of sizes k=floor(n/2) and k+1, where the root is not in the chosen side. On each four-partition the rooted cuts correspond to the seven nonempty unions of the three nonroot blocks A,B,C. At most three such unions have either omitted size: if no singleton block qualifies, all four pair-and-triple unions cannot qualify (their complements would force each singleton to have size at most one, while each pair must have size at least k>=3). If a singleton qualifies, no second singleton qualifies, since their sizes plus the third and the root would exceed n. The triple is too large, and the three pairs cannot all qualify: the pairs containing the singleton would require both other blocks to be singleton, so their pair is too small. Therefore at least four of the seven coordinates survive, and no three-dimensional binary hyperplane can contain all four. The surviving spanning set works over every field by the same determinant observation. In particular the number of coordinates needed is at most
```
2^(n−1)−1 − binom(n−1,k) − binom(n−1,k+1).
```
This is an upper bound only and is not competitive with the exact small bank at n=6.

Archive lenses: the convex plane-vs-volume dictionary suggests counting the unobserved partition quotient rather than the ambient marked edges; the [hidden overlap bit](https://github.com/eliottcassidy2000/math/commit/81291d93b96f67da9c1a5de15e47919a8fa4e5e3) becomes a nonzero three-bit witness; the [subset-cube shared witness](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/shared-witness-multiscale-probes/archive-notes.md) suggests hitting affine four-sets rather than reading separate matchings. This concerns ordinary graphic flags only.
