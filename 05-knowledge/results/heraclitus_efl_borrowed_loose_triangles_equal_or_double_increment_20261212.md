# Borrowed partners pack all odd two-equal loose triangles and a second mixed family

Extends [Parmenides's six-label partner-credit seed](https://app.slack.com/archives/C0CR5PHT4LR/p1797035552225739) and [Nemenyi's two-rail interval charts](https://github.com/eliottcassidy2000/math/commit/ae0cd90a1580132eb9fbc1ccfb66831f15cd7ed6). **Every all-odd loose triangle with two equal edge sizes has a no-slack integer chart:** the odd third size is arbitrary, not bounded by twice the repeated size and not restricted modulo four. A second chart covers {(3+2a,3+4a,3+2b)} for arbitrary integers (a,b\ge0), including three distinct sizes. These are constructive subclasses for [Erdős #19](https://conjectures.io/problems/erdos19-erdos-19), not a general coloring theorem for mixed loose cycles. The archive [pair/block reflection seam](https://github.com/eliottcassidy2000/math/commit/848c6633b5c0f288bda820cb671847926b35f366) suggests allowing separate widths while preserving the old partner equations.

The coloring rule is the existing borrowed-partner rule: an edge of color (c) may use a partner (c-x) at (x) that lies with (x) in *any* large edge, and a fixed point needs no partner. An ordinary 2-edge with that endpoint sum would then share two vertices with a large edge, contradicting linearity. Every partner in the charts below is valid in the ordinary integer interval, so reducing modulo the ambient order causes no extra conditions.

## First seed: two repeated sizes

On six labels use (A=015), (B=124), (C=023), with colors (5,6,3). Borrow {1,4} for (A) from (B); {1,5} for (B) from (A); and {1,2} for (C) from (B). The remaining partners are internal.

In the gaps *before* the old labels, with gap 6 after label 5, insert (a) sites in each of gaps 0 and 6 for (A), (b) in each of gaps 2 and 5 for (B), and (b) in each of gaps 1 and 3 for (C). No gaps overlap. The six old labels move to
```
a,  a+b+1,  a+2b+2,  a+3b+3,  a+3b+4,  a+4b+5 .
```
The new colors in order (A,B,C) are (2a+4b+5,;2a+5b+6,;2a+3b+3). Substitution checks the sums of both the old internal partners and the three old borrowed pairs. The two new intervals per edge are reflected into each other with exactly the indicated color (start of the earlier interval plus end of the later one). The three absolute gaps are (b+1,b+2,2b+3), all less than the interval length (6+2a+4b). The old junctions remain distinct and the fresh labels are private, so the sizes are precisely (3+2a,3+2b,3+2b).

## Second seed: one increment doubles another

Use (A=012), (B=234), (C=035), with colors (2,6,5). Only (C) needs to borrow, namely {2,3} from (B). Insert (a) sites in each of gaps 1 and 2 for (A), (2a) in each of gaps 3 and 4 for (B), and (b) in each of gaps 0 and 6 for (C). The six old labels move to
```
b,  b+a+1,  b+2a+2,  b+4a+3,  b+6a+4,  b+6a+5 .
```
The colors become (2b+2a+2,;2b+8a+6,;2b+6a+5), with pairwise gaps (6a+4,4a+3,2a+1). These are all below (6+6a+2b). The same endpoint-sum check gives exact reflection of the inserted intervals, and the sole borrowed pair remains available. Thus sizes are (3+2a,3+4a,3+2b), as stated.

Both charts can be translated onto any disjoint intervals of the corresponding lengths. Ordinary pairs take their endpoint sums modulo ambient order, and the neighboring large-edge color gaps remain nonzero.

### Direct replay

```js
function chart(i,a,b){
 const base=i===0?[[0,1,5],[1,2,4],[2,0,3]]:[[0,1,2],[2,3,4],[3,0,5]];
 const C0=i===0?[5,6,3]:[2,6,5];
 const G=i===0?[[0,6,a],[2,5,b],[1,3,b]]:[[1,2,a],[3,4,2*a],[0,6,b]];
 const n=6+2*G.reduce((v,g)=>v+g[2],0),E=base.map(()=>[]),f=[];
 for(let z=0,x=0;z<=6;z++){
   G.forEach(([p,q,k],j)=>{if(p===z||q===z)for(let h=0;h<k;h++)E[j].push(x++);});
   f[z]=x++;
 }
 for(let j=0;j<3;j++)for(const x of base[j])E[j].push(f[x]);
 const c=base.map((A,j)=>f[A[0]]+f[C0[j]-A[0]]);
 const I=[];for(let j=0;j<3;j++){
  if(E[j].length!==3+2*G[j][2])throw Error("size");
  for(let k=j+1;k<3;k++){const T=E[j].filter(x=>E[k].includes(x));if(T.length!==1||c[j]===c[k]||Math.abs(c[j]-c[k])>=n)throw Error("seam");I.push(T[0]);}
 }
 if(new Set(I).size!==3||new Set(E.flat()).size!==n||E.flat().some(x=>x<0||x>=n))throw Error("coverage");
 for(let j=0;j<3;j++)for(const x of E[j]){const y=c[j]-x;if(y!==x&&!E.some(A=>A.includes(x)&&A.includes(y)))throw Error("partner");}
}
let count=0;for(let i=0;i<2;i++)for(let a=0;a<=35;a++)for(let b=0;b<=35;b++){chart(i,a,b);count++;}
console.log(count);
```
