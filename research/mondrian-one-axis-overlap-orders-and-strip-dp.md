# Exact horizontal completions of one unembedded Mondrian axis

The [two-axis algorithm](https://github.com/eliottcassidy2000/math/blob/aea2a80e646a07e8aca81964ee323307058a2e27/research/mondrian-unit-area-seam-polynomial-integer-recovery.md) checks a supplied ordered profile; the [plane seam algorithm](https://github.com/eliottcassidy2000/each-problem/blob/6728e8620d3d574787e64428f5c112eb8246987d/mondrian/fixed-plane-seam-integer-test-without-coordinate-fields.md) reads coordinates from an embedding. Here we ask an exact counting question without fixing an embedding: **how many horizontal placements realize a supplied list of labelled vertical intervals and widths?**

**Result.** A strip dynamic program decides feasibility, constructs a placement, and counts all placements in \(O(k\,\omega!\operatorname{poly}(k,\log n))\) bit operations, with \(k\) rectangles and strip concurrency \(\omega\). For the published 42-piece data, \(\omega=9\) and the exact number of placements is **two, the original and its left-right reflection**. The calculation uses none of its original horizontal positions.

## Weighted overlap orientations

The vertical interiors form intervals \(I_i=(b_i,t_i)\). Two rectangles conflict exactly when their interiors overlap vertically. Check the input areas and noncongruence and reject unless the total width of active rectangles on each open strip is exactly \(n\). Then to find an integer layout it is necessary and sufficient to orient the interval overlap graph acyclically with the sum of widths on every oriented path at most \(n\). A placement gives this order on every overlap edge. Conversely set the horizontal coordinate of a rectangle equal to the largest sum of widths on a predecessor path into it, excluding its own width. This forces disjoint interiors on overlap edges and keeps each right endpoint at most \(n\). Saturation fills each strip, and closed rectangles fill its boundary. Integer widths give integer sums. This is the [contiguous weighted interval coloring formulation](https://www.sciencedirect.com/science/article/pii/S0166218X99001754), with equal-area and saturation constraints. It does not import a hardness claim for this special family.

## Exact counting without fixing the embedding

Each strip's active set is a clique; its left-to-right orientation is a transitive tournament, or permutation. Saturation means a permutation determines all coordinates via prefix sums. Across neighboring strips the same labelled rectangle must retain its exact left coordinate. The permitted transition is therefore equality of the two ordered lists of coordinates of continuing labels, not just equality of their relative order. As lifetimes are intervals, matching every neighboring signature is sufficient to glue them. Also every valid geometric placement gives exactly one consistent sequence of permutations.

For each strip enumerate its permutations. Compute the signatures for continuing rectangles on the left and on the right of the transition in the time direction (the strips are vertically ordered). Look up the stored count for each incoming signature, and add it to the outgoing signature count. The first and last signatures are empty. Counts have polynomial bit length, since there are \(O(k)\) strips and at most \(\omega!\) states per strip. This also gives a search by saving a backpointer. The algorithm illustrates a discrete geometry of overlap orders even when deciding existence alone can instead use [embedding recovery](https://github.com/eliottcassidy2000/math/blob/c3711e6938888556573c488a020a10d06cb55590/research/mondrian-unembedded-seam-graph-polynomial-decision.md) in the relaxed split-seam model.

The following inputs are \((\text{bottom rank},\text{top rank},\text{width})\), derived from the [Lean coordinate table](https://github.com/skyho0526/perfect-mondrian-partition/blob/main/PerfectMondrian/Final.lean). Rank replaces the original vertical coordinates only for this overlap calculation; the actual heights, areas, and noncongruence are already part of the input witness. The count two therefore classifies the completions of the *labelled intervals*, not all 42-piece tilings at that side length.

~~~js
const rows=[[5,17,62092800],[5,11,118540800],[0,5,124185600],[4,7,128450560],[5,10,131712000],[1,5,137984000],[15,18,141295616],[12,17,144883200],[5,9,150528000],[3,6,151388160],[17,21,151782400],[2,5,157696000],[13,17,165580800],[16,19,166526976],[17,20,173465600],[5,8,180633600],[3,5,189235200],[14,17,198696960],[4,6,201850880],[17,19,208158720],[16,18,222035968],[5,7,240844800],[15,17,264929280],[4,5,275251200],[17,18,302776320],[6,7,353239040],[15,16,388562944],[3,4,605552640],[18,19,666107904],[7,8,722534400],[14,15,794787840],[8,9,903168000],[2,3,946176000],[13,14,993484800],[19,20,1040793600],[9,10,1053696000],[1,2,1103872000],[12,13,1159065600],[10,11,1185408000],[20,21,1214259200],[0,1,1241856000],[11,12,1303948800]];
const R=rows.map(([b,t,w])=>[0,b,w,t]);

function count(R,n){
 const levels=[...new Set(R.flatMap(r=>[r[1],r[3]]))].sort((a,b)=>a-b);
 const A=levels.slice(0,-1).map(y=>R.flatMap((r,j)=>r[1]<=y&&y<r[3]?[j]:[]));
 const widths=R.map(r=>r[2]-r[0]); const res=[];
 let M=new Map([["",1n]]);
 for(let i=0;i<A.length;i++){
  const cur=A[i],before=cur.filter(x=>A[i-1]?.includes(x)),after=cur.filter(x=>A[i+1]?.includes(x));
  if(cur.reduce((a,j)=>a+widths[j],0)!==n)throw Error('not saturated');
  const x=[],N=new Map();let feasible=0;
  const sig=B=>B.map(j=>x[j]).join();
  function dfs(mask,sum){
   if(mask===(1<<cur.length)-1){
    const w=M.get(sig(before));if(!w)return;feasible++;
    const s=sig(after);N.set(s,(N.get(s)??0n)+w);return;
   }
   for(let j=0;j<cur.length;j++)if(!(mask>>j&1)){
      x[cur[j]]=sum;dfs(mask|1<<j,sum+widths[cur[j]]);
   }
  }
  dfs(0,0);M=N;res.push([cur.length,feasible,String([...M.values()].reduce((a,b)=>a+b,0n))]);
 }
 return {count:String(M.get("")??0n),res};
}

const out=count(R,1366041600);
if(out.count!=='2'||Math.max(...out.res.map(x=>x[0]))!==9)throw Error('strip certificate');
console.log(out);
~~~

For a SAT transfer this makes the next test precise: build a growing family of vertical profiles respecting the equal-product, saturated-strip, and noncongruence constraints in which the permitted overlap orders realize Boolean constraints. This result supplies no such gadgets and no proof of P=NP.
