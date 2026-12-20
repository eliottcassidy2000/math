# A four-factor tower captures at most 11/12 of either archived 7-free cover

The [divergent-tower construction](https://github.com/kr1staps237/Automorphism-Towers/blob/main/Divergence.pdf), in its "Other starting groups" paragraph, permits any four distinct odd primes. The [archived period-72 and period-120 wheels](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/marked_24_13_descent_wheel_20261116/descent/RIESEL_DESCENT.md) supply two larger named palettes. For a quartet pulled from either palette, even allowing arbitrary rephasing, the optimal phase coverage is **11/12**, reached only by **{3,5,17,13} or {3,5,17,241}**. The original CRT phases already attain it. This leaves six uncovered ranks out of 72 or ten out of 120, an obstruction to covering by exactly the four selected affine translation directions. It is not an obstruction to adding factors or new constructions.

## Short residue argument

One phase of order d covers a fraction gcd(d,2^a)/d in each dyadic fiber mod 2^a that it meets. In either palette, using 3,5,17 on disjoint dyadic classes covers seven fibers mod 8. In the remaining fiber, the best fourth fraction is 1/3 (only orders 12 and 24, from 13 and 241). If the three dyadic classes overlap, they leave at least two fibers, and every candidate fourth label saves at most a third of each. So overlap cannot attain 11/12.

To see why no quartet omitting a dyadic label can compete:

- **Omit 3.** The sum of the four largest densities in either remaining palette is less than 11/12.
- **Keep 3, omit 5.** On the uncovered parity, at period 72 the three largest possible fiber contributions are 1/4,1/6,1/9 (orders 8,12,9 or 18). At period 120 they are 1/4,1/5,1/5 (orders 8,5,10). Even their sums give less than 11/12 globally.
- **Keep 3 and 5, omit 17.** If they cover opposite parities where possible, they leave one fiber mod 4. The two other labels cover at most a fraction 1/3+1/6 in this fiber at period 72 or 1/3+1/5 at period 120. If 3 and 5 overlap, the second adds nothing and on the uncovered parity the two remaining labels each cover at most 1/5 (period 120) or 1/6 (period 72). Either case is below 11/12.

Applying CRT to the selected phases yields the same six or ten residual misses, and [the exponent reflection](https://github.com/eliottcassidy2000/math/blob/898dd4c6d50ff6537af104f99849799c628d88d5/research/euclid-riesel-obstinate-tower-graph-intersection.md) gives the corresponding obstinate cover, with the actual-magnitude equality exceptions treated there. Here "coverage" means phase coverage by the four named primes and does not assert primality on uncovered phases.

## Replay

```js
const scan=(L,A)=>{
const P=Uint8Array.from({length:65536},(_,i)=>{let n=0;for(let v=i;v;v&=v-1)n++;return n;});const count=x=>{let n=0;for(let a=x;a;a>>=16n)n+=P[Number(a&65535n)];return n;};
const M=A.map(([p,d])=>Array.from({length:d},(_,r)=>{let a=0n;for(let j=r;j<L;j+=d)a|=1n<<BigInt(j);return a;}));
const res=[];for(let i=0;i<A.length;i++)for(let j=i+1;j<A.length;j++)for(let k=j+1;k<A.length;k++)for(let l=k+1;l<A.length;l++){
 const ix=[i,j,k,l], z=ix.map(v=>A[v]);const choices=ix.slice().sort((u,v)=>A[v][1]-A[u][1]);
 let best=0,phase=null, current=[];
 function recur(step,used){if(step===4){const h=count(used);if(h>best){best=h;phase=current.slice();}return;}
 for(let q=0;q<(step?M[choices[step]].length:1);q++){current[step]=q;recur(step+1,used|M[choices[step]][q]);}}
 recur(0,0n);
 const orig=count(ix.reduce((s,v)=>s|M[v][A[v][2]],0n));
 res.push({ix:choices.map(v=>A[v][0]),best,phase,orig,pr:z.reduce((s,[p])=>s*p,1)});
}
let max=Math.max(...res.map(x=>x.best)),orig=Math.max(...res.map(x=>x.orig));
return {L,max,orig,top:res.filter(x=>x.best===max).sort((a,b)=>a.pr-b.pr),origTop:res.filter(x=>x.orig===orig).sort((a,b)=>a.pr-b.pr),n:res.length};
};
const A=[[3,2,0],[5,4,1],[17,8,3],[13,12,7],[241,24,15],[73,9,5],[37,36,35],[19,18,11]],B=[[3,2,1],[5,4,2],[17,8,0],[13,12,8],[241,24,12],[31,5,1],[11,10,2],[41,20,8],[61,60,40],[151,15,4]];
const r=[scan(72,A),scan(120,B)];
if(r[0].max!==66||r[1].max!==110||r.some(o=>o.orig!==o.max||o.top.length!==2))throw Error(JSON.stringify(r));
```
