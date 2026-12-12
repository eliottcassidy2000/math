# Two exact obstructions to inserting an adjacent twin pair over a five-vertex link

2026-12-12. **FINITE-EXACT with a standalone replay.** Complements the [single-vertex five-link extension](https://github.com/eliottcassidy2000/each-problem/commit/4c32b7dca299bcafe2333dcfeccca56370aa5403) and the [three-page physical core certificate](https://github.com/eliottcassidy2000/math/blob/082d705ad15daf0f3663496a9ef8b01d9eb9d052/research/lagrange_erdos151_three_page_triangle_core_20261212.md). This is a local extension test for the edge-color selector used in Erdős #151, not a proof of the general conjecture.

Let H be a graph on at most five vertices with its existing edges colored red or blue and no monochromatic triangle. Insert two adjacent vertices u,v, each adjacent to every vertex of H. Other vertices of the host, if any, have no edges to u,v. The edge uv is initially free. Call a vertex w of H a *red-forcing apex* if it has two blue edges to leaves connected by a red edge; define blue-forcing by exchanging the colors. Both new edges uw and vw must be red when the apex is red-forcing: otherwise whichever new vertex used blue at the apex would need red to both leaves, making a red triangle with the base.

The exact obstructions to extending the coloring are just these two patterns, present as color-preserving subgraphs up to global color swap:

1. A forcing apex and an incident edge of its forced color to an extra leaf. The apex forces that color at both new vertices; the extra leaf must receive the other color at both. Neither choice for uv is legal.
2. Two oppositely forcing triangles sharing exactly one vertex, with neither apex at the common vertex. One apex forces both new edges red, the other forces both blue, again disallowing both choices of uv.

Extra edges in H cannot repair either obstruction. Conversely the finite enumeration below covers every coloring of a graph on five vertices, with missing edges treated as a third state; smaller H embeds by unused isolated labels. In particular **every triangle-free five-vertex link admits the adjacent-twin extension, for any exterior valid coloring**. If the link is bipartite the same extension even allows either color of uv: use one proper two-coloring of H on the spokes at u and its opposite at v.

## Why the five-link case is structurally relevant

An edge uv of degree-six vertices with five common neighbors has no other neighbors at either end. Thus u,v are adjacent twins with exactly this five-vertex link. If a proposed selector proof removes such a pair, the local extension may fail not because of the individual degree budget but because the exterior coloring forces opposite choices. The obstruction pattern is monotone under adding precolored edges; a favorable coloring of one link is not a simultaneous exterior coloring for multiple marked links.

## Exact replay

Represent old edge colors by 1 and 2, with 0 missing. For one added vertex, a five-bit spoke vector is legal iff no precolored edge has both endpoints assigned its color. Two legal vectors a,b extend with color 1 on uv iff a OR b is all ones, and with color 2 iff a AND b is zero (bits 0,1 stand for colors 1,2). We scan all 59,049 input states. The mask records whether color 1, color 2, both, or neither are possible. Among inputs already free of a monochromatic triangle, there are respectively 4,122, 4,122, 6,001 and 14,952 states. For every failing state it suffices to check for the two motifs; no uniqueness based on a representative search is assumed.

```js
const E=[];
for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)E.push([i,j]);
const I=(a,b)=>E.findIndex(([x,y])=>x===Math.min(a,b)&&y===Math.max(a,b));
const T=[];
for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)for(let k=j+1;k<5;k++){
 T.push([I(i,j),I(i,k),I(j,k)]);
}
const masks=[0,0,0,0], all=Array.from({length:32},(_,i)=>i);
for(let z=0;z<59049;z++){
 const s=E.map((_,j)=>Math.floor(z/3**j)%3);
 if(T.some(([a,b,c])=>s[a]&&s[a]===s[b]&&s[a]===s[c]))continue;
 const spokes=all.filter(x=>E.every(([a,b],j)=>
   !s[j]||(x>>a&1)!==s[j]-1||(x>>b&1)!==s[j]-1));
 let m=0;
 for(const a of spokes)for(const b of spokes){
  if((a|b)===31)m|=1;
  if((a&b)===0)m|=2;
 }
 masks[m]++;
 const triples=[];
 for(let a=0;a<5;a++)for(let b=0;b<5;b++)for(let c=b+1;c<5;c++){
   if(a===b||a===c)continue;
   const x=s[I(a,b)],y=s[I(a,c)],d=s[I(b,c)];
   if(x&&x===y&&d===3-x)triples.push({a,b,c,d});
 }
 const paw=triples.some(({a,b,c,d})=>Array.from({length:5},(_,j)=>j).some(j=>
   j!==a&&j!==b&&j!==c&&s[I(a,j)]===d));
 const bow=triples.some(x=>triples.some(y=>{
   if(x.d===y.d||x.a===y.a)return false;
   const v=[x.a,x.b,x.c], w=[y.a,y.b,y.c];
   return v.filter(i=>w.includes(i)).length===1&&
     !w.includes(x.a)&&!v.includes(y.a);
 }));
 if((m===0)!==(paw||bow))throw Error("extension classification at "+z);
}
if(masks.join()!=="14952,4122,4122,6001")throw Error("census");
console.log(masks);
```
