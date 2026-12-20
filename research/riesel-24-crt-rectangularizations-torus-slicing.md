# A 24-wheel on a 3 by 8 Mondrian-style board: 368 rectangularizations, no four-way junctions

Start from the [two archived normalized Riesel covers](https://github.com/eliottcassidy2000/math/blob/a196f94b405882f82ff5aecc3a862e33f25376f7/05-knowledge/results/harmonic_reader_residual_20261116/WHEELS.md), A=(0,1,0,7,3,23), B=(0,1,0,11,3,7), with guard primes 3,5,7,13,17,241 and orders 2,4,3,12,8,24. Each translated cover has sixteen singly guarded slots and eight doubly guarded slots. Assign each slot to exactly one of its guards, giving 256 ownership configurations per phase.

Use the literal CRT chart x=e mod3, y=e mod8. Display the y axis in binary bit-reversal order (0,4,2,6,1,5,3,7), so every dyadic coset is an interval. The guards become rectangular strips or rectangles: the order-2,4,8 guards are full-height strips of widths 4,2,1; order 3 is an entire row; order 12 a row of width 2; order 24 one cell. The first three strips are disjoint. This is a six-owner overlapping rectangular covering of 24 unit cells, not a perfect equal-area Mondrian partition.

Require each of the six owners to have one nonempty axis-aligned rectangle after assigning overlaps. For A with phase 0 there are **7** assignments, B has **8**, even though the two archived Fourier magnitudes agree and their uncut phase structures are equivalent. Across all 48 translations there are exactly **368** such assignments:
```
assignments per cover    3   7   8   9   10  12
number of covers        16   4   4   4    8  12
```
The number depends on the marked planar seam; for the three cyclic orders of the x rows, the normalized A totals are 7,8,3 and B totals are 8,7,3.

Most importantly, **none of the 368 has an interior four-way junction**, yet **16 are not recursively guillotinable**. Thus the local absence of a four-way crossing does not imply global slicing. After exhausting all available full cuts, each of the 16 nonslicing plans has a unique irreducible core, with exactly one interior tile, always 241:
- Four have a 5-owner core {3,7,13,17,241}.
- Eight have a 5-owner core {5,7,13,17,241}.
- Four have the entire six-owner core.

One five-piece core occurs for A shifted by 2, after removing the prime-5 strip:
```
3 3 3 3  13 13
3 3 3 3 241 17
7 7 7 7   7 17
```
The interior singleton is 241, surrounded cyclically by four rectangles. No four tiles meet at a point, but no full straight cut can separate any of the remaining tiles. It is a marked pinwheel obstruction.

## Torus, tournament, and three-to-five transfer

Before bit reversal, the CRT chart is a periodic 3 by 8 torus. The unit advance e→e+1 moves in both coordinates. Its 24-step closed lift winds 8 times around the 3-direction and 3 times around the 8-direction: the primitive (8,3) slope, which becomes a torus knot under the usual embedded-torus realization. Bit reversal is a discrete relabeling, not a homeomorphism preserving nearest-neighbor geometry. Hence the rectangularization counts really do measure an extra seam choice. They must not be identified with topological knot invariants.

For a tournament counterpart, the archived [canonical carousel cycle](https://github.com/eliottcassidy2000/math/blob/783b1fe87f1502c85cb994f2a676d93817eef205/05-knowledge/results/nim39_fraction_dynamics_20261210/MOORE-TOURNAMENT-TREE.md) is a degree-two Moore cycle read back from triangle counts. The 24-phase loop itself has even size and is not such a Moore cycle; adjoining a marked seam gives the odd length 25, a degree-two Moore cycle of diameter 12, and its carousel tournament. Forgetting the seam loses the chosen cut of the 24 addresses. At degree three, splitting the two cyclic steps on the 5-vertex carousel into two pentagonal layers and gluing corresponding vertices by a perfect matching gives the Petersen graph exactly. Its primal step-1 cycle and star step-2 cycle are two different readings of the same five marks. This is an example of the 3→5 transition with an extra relational direction, not an identification of the planar tilings, the five Platonic solids and the Riesel cover.

There are two distinct finite topologies here. The reachability topology of a strong carousel collapses to the indiscrete topology, while the marked owner partition of the 24 phase positions is neither discrete nor indiscrete (six ownership atoms). Forgetting the within-owner positions preserves the six names but can erase the cyclic pinwheel. In the [linked automorphism tower manuscript](https://github.com/kr1staps237/Automorphism-Towers/blob/main/Divergence.pdf), section 9 permits any four distinct odd primes; the four outer pinwheel labels give such a choice, conditional on its theorem. The center label 241 is the missing harmonic guard already detected in the [two-mode test](https://github.com/eliottcassidy2000/math/blob/a67a071f5ff066bb70d1bfbf40a6ba21de9c5c01/research/riesel-wheel-two-sparse-fourier-modes-detect-all-guard-loss.md). The thin degree-two phase and four-factor tower are not the same dynamics. The common marked pinwheel is the concrete comparison.

The user's [four-way Mondrian example](https://github.com/FreemanSlaughter/perfect-mondrian/blob/474bbbab78bb62546f3905c483e91a5e4a085661/four-way-junction/README.md) creates its crossing by aligning two rational boundary cuts. Its [hexagon projection theorem](https://github.com/FreemanSlaughter/perfect-mondrian/blob/474bbbab78bb62546f3905c483e91a5e4a085661/hexagon/improvements/projection_bounds.md) lifts three directions into Z³ and uses cancellation of internal edges to obtain three marked square projections. Our finite board has the two CRT directions and a possible cyclic winding, and the irreducible core shows why projected boundary data alone need not identify the seam. This does not claim a perfect Mondrian certificate or a new result about the hexagon minimum. The analogous difficulty for elliptic Frobenius graphs is to compare the same marked data across local and global charts; this board provides a concrete finite test, not the height inequality.

## Exact replay

```js
const all=(()=>{
const P=[3,5,7,13,17,241],D=[2,4,3,12,8,24],A=[0,1,0,7,3,23],B=[0,1,0,11,3,7],Y=[0,4,2,6,1,5,3,7],out=[];
for(const [name,R0] of [["A",A],["B",B]])for(let t=0;t<24;t++){const R=R0.map((r,i)=>(r+t)%D[i]);
 let cells=[];for(let x=0;x<3;x++)for(let y=0;y<8;y++){let e=Array.from({length:24},(_,i)=>i).find(i=>i%3===x&&i%8===Y[y]);cells.push({x,y,e,G:P.map((_,i)=>i).filter(i=>e%D[i]===R[i])});}
 let plans=[];function f(i,a){if(i===24){let rect=[],ok=true;for(let k=0;k<6;k++){let C=cells.filter((_,j)=>a[j]===k);if(!C.length){ok=false;break;}let x0=Math.min(...C.map(c=>c.x)),x1=Math.max(...C.map(c=>c.x)),y0=Math.min(...C.map(c=>c.y)),y1=Math.max(...C.map(c=>c.y));if(C.length!==(x1-x0+1)*(y1-y0+1)){ok=false;break;}rect.push([P[k],x0,y0,x1-x0+1,y1-y0+1]);}
 if(ok)plans.push({rect,grid:Array.from({length:3},(_,x)=>a.slice(x*8,x*8+8).map(k=>P[k]))});return;}
 for(const k of cells[i].G)f(i+1,[...a,k]);}f(0,[]);out.push({name,t,plans});
}
return out;})();
function slice(g,x0,x1,y0,y1){
 let S=new Set;for(let x=x0;x<x1;x++)for(let y=y0;y<y1;y++)S.add(g[x][y]);
 if(S.size===1)return {count:1,cores:[]};
 let n=0,cores=[];
 for(let x=x0+1;x<x1;x++)if(Array.from({length:y1-y0},(_,i)=>g[x-1][y0+i]!==g[x][y0+i]).every(Boolean)){
  let a=slice(g,x0,x,y0,y1),b=slice(g,x,x1,y0,y1);n+=a.count*b.count;cores.push(...a.cores,...b.cores);}
 for(let y=y0+1;y<y1;y++)if(Array.from({length:x1-x0},(_,i)=>g[x0+i][y-1]!==g[x0+i][y]).every(Boolean)){
  let a=slice(g,x0,x1,y0,y),b=slice(g,x0,x1,y,y1);n+=a.count*b.count;cores.push(...a.cores,...b.cores);}
 if(n===0&&!cores.length){
  let inner=[...S].filter(p=>{for(let x=x0;x<x1;x++)for(let y=y0;y<y1;y++)
   if(g[x][y]===p&&(x===x0||x===x1-1||y===y0||y===y1-1))return false;return true;});
  cores.push({S:[...S].sort((a,b)=>a-b),inner});
 }
 return {count:n,cores};
}
const hist={},slicing={},cores={};let total=0,cross=0;
for(const a of all){hist[a.plans.length]=(hist[a.plans.length]??0)+1;
 for(const z of a.plans){total++;const g=z.grid;
  for(let x=0;x<2;x++)for(let y=0;y<7;y++)cross+=Number(new Set([g[x][y],g[x+1][y],g[x][y+1],g[x+1][y+1]]).size===4);
  const r=slice(g,0,3,0,8);slicing[r.count]=(slicing[r.count]??0)+1;
  if(!r.count){if(r.cores.length!==1||String(r.cores[0].inner)!=="241")throw Error("core");let k=String(r.cores[0].S);cores[k]=(cores[k]??0)+1;}
 }}
if(total!==368||cross||slicing[0]!==16||
 String([3,7,8,9,10,12].map(k=>hist[k]))!=="16,4,4,4,8,12"||
 cores["3,7,13,17,241"]!==4||cores["5,7,13,17,241"]!==8||
 cores["3,5,7,13,17,241"]!==4)throw Error("census");
```
