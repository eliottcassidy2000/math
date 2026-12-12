# A universal nine-phase ghost-triangle table

[Shannon's 81-vertex example](https://github.com/eliottcassidy2000/math/blob/4ef77a400ef27987b327dad9fa8169ca63833129/05-knowledge/results/shannon_erdos151_nine_phase_ghost_triangle_defect_20261212.md) permits red target triangles only if they do not lift to the physical Cayley board. [The nine-phase triangle-free-target dichotomy](./euler_erdos151_vertex_phase_nine_dichotomy_and_unicyclic_sharp_27_20261212.md) gives the zero-ghost case. This note gives the whole unweighted Pareto table and structural ghost lower bound, applying to every four-direction projection onto F3².

Assume all four projective directions occur in the image, with no zero step. Every pure affine line triangle is a physical projected triangle. For three distinct projective directions, if any corresponding source mixed triangle projects with rank two, then the entire orbit of 18 phase triangles of that type is required. Indeed a source plane maps bijectively to the target plane and contains all affine triangles of that type. Every projected triangle is thus pure or one of a set of mixed types, each of which is specified by the missing fourth direction. GL(2,3) acts as S4 on the projective directions, so the unweighted result depends only on the number j of required mixed types.

Required triangles must see both colors. Outside these required triples, a red triangle is called a ghost; blue triangles need not be charged. All 36 phase edges are allowable since all four directions occur.

## Structural lower bound and impossibility

For j>=1 choose one retained mixed type. Its cross edges make K_(3,3,3), and the pure triangles on the fourth direction give one red edge in each part. The six endpoints make a K6 with no blue triangle: an internal pair is red, and a transversal all-blue triangle is prohibited. In an arbitrary red-blue K6 there are at least **two** monochromatic triangles. Indeed the total is 20−(1/2) sum_v d_red(v)(5−d_red(v)), each summand at most six. Thus at least two red triangles already occur on these six endpoints, and each must be a ghost.

If the whole phase graph has exactly two ghosts, both are on those six vertices. All six degree products must then equal six, so red degrees in that K6 are 2 or 3. The two ghosts therefore cannot meet in exactly one vertex: that vertex would have red degree at least four. They can share an edge or be disjoint, which the replay shows are both realizable.

For j>=3, choose a direction d such that every mixed triangle containing a d-edge is retained: if a type is omitted, take its missing direction. On the union of any two parallel d-lines, every triple contains a d-edge, since one line supplies at least two vertices. All those triples are retained (pure or mixed). This gives a K6 with no monochromatic triangles, impossible. Thus nine untagged phases cannot work at all for j>=3, even allowing arbitrary ghosts.

## Exact unweighted frontier

The pairs below are (red target edges, ghosts). Other pairs are dominated (there is a pair no larger in either coordinate). All counts refer to one fixed named set of required types, not to physical edge fibers and not to quotients of the 81-vertex board.

| j | Pareto-optimal pairs | Number of possible ghost pairs at the two-ghost optimum |
|---|---|---|
| 0 | (12,0) | not applicable |
| 1 | (13,2), (12,3) | 189 sharing one edge, 162 disjoint |
| 2 | (15,2), (14,8) | 36 sharing one edge, 18 disjoint |
| 3 or 4 | no untagged phase rule | not applicable |

The 12 pure lines are edge-disjoint, so 12 red edges is always a lower bound. The remaining frontier statements and the pair counts have exact exhaustive replay below. Starting from the forced colors, a positive unsatisfied clause branches on its first possible red edge, so every completion is represented; red budgets and the ghost quota prune monotonically. A complete solution can color all unset pairs blue. At quota two it already has two ghosts by the structural bound, so extra red edges cannot change the name of that pair; this makes pair enumeration exact without enumerating every full coloring.

This refines the difference between a triangle-free target and a target only required to be triangle-free after lifting. Physical edge budgets use extra fiber multiplicities and need not equal the numbers in this unweighted table.

```js

const add=(a,b)=>(a%3+b%3)%3+3*((a/3|0)+(b/3|0))%9,neg=a=>add(a,a),d=(a,b)=>add(a,neg(b)),dir=a=>Math.min(a,neg(a)),P=[1,3,4,5],E=[],T=[];
for(let i=0;i<9;i++)for(let j=i+1;j<9;j++)E.push([i,j]);
const id=(a,b)=>E.findIndex(([i,j])=>i===a&&j===b);
for(let i=0;i<9;i++)for(let j=i+1;j<9;j++)for(let k=j+1;k<9;k++){const es=[id(i,j),id(i,k),id(j,k)],ty=new Set(es.map(z=>dir(d(...E[z]))));T.push({es,typ:ty.size===1?-1:P.findIndex(x=>!ty.has(x))});}


function bounded(mask,cap,limit=36,given=[],exhaust=false){
 const toMask=es=>es.reduce((s,i)=>s|1n<<BigInt(i),0n);
 const C=T.filter(z=>z.typ<0||(mask>>z.typ&1)).map(z=>toMask(z.es));
 const G=T.filter(z=>z.typ>=0&&!(mask>>z.typ&1)).map(z=>toMask(z.es));
 let n=0;const pairs=new Map();
 function pop(x){let n=0;for(;x;x&=x-1n)n++;return n;}
 function go(R,B){n++;let m,c,again=true;while(again){again=false; m=4;c=0n;
  for(const t of C)if(!(t&R)){const a=t&~B;if(!a)return null;const z=pop(a);
   if(z===1){R|=a;again=true;}else if(z<m){m=z;c=a;}}
  for(const t of C)if(!(t&B)){const a=t&~R;if(!a)return null;if(pop(a)===1){B|=a;again=true;}}
  if(pop(R)>limit)return null;
  const g=G.filter(t=>(t&R)===t).length;if(g>cap)return null;
  if(g===cap)for(const t of G)if(!(t&B)&&(t&R)!==t){const a=t&~R;if(pop(a)===1){B|=a;again=true;}}
  if(R&B)return null;
 }
 if(!c){if(!exhaust)return R;const v=G.filter(t=>(t&R)===t);if(v.length===2){const A=v.map(t=>new Set(E.flatMap((e,i)=>t>>BigInt(i)&1n?e:[])));pairs.set(v.map(x=>x.toString()).join(','),[...A[0]].filter(u=>A[1].has(u)).length);}return null;}for(let t=c;t;t&=t-1n){const a=t&-t,u=go(R|a,B);if(u!==null)return u;B|=a;}return null;}
 const R=go(toMask(given),0n);if(R===null)return {n,pairs:[...pairs.values()].reduce((z,h)=>(z[h]=(z[h]??0)+1,z),{})};return {n,g:G.filter(t=>(t&R)===t).length,red:pop(R),es:E.filter((_,i)=>R>>BigInt(i)&1n)};
}

for(const [m,g,e,w] of [[0,0,12,1],[1,2,12,0],[1,2,13,1],[1,3,12,1],
 [3,2,15,1],[3,7,14,0],[3,8,14,1],[3,84,13,0]])
 if(+(bounded(m,g,e).red!==undefined)!==w)throw Error([m,g,e]);
const got=[bounded(1,2,36,[],true).pairs,bounded(3,2,36,[],true).pairs];
if(JSON.stringify(got)!=='[{"0":162,"2":189},{"0":18,"2":36}]')throw Error(got);
console.log(got);
```
