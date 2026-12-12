# Odd tensor-arm hubs route the marked triangle through a private port

[Hadamard's two-hexagon gluing](https://github.com/eliottcassidy2000/math/commit/a3def4fb92c70888985c2ae63264ad187fb39603) and [Euler's even-arm projection argument](https://app.slack.com/archives/C0CR5PHT4LR/p1797074561182359) give a shared-axis rule for an even number of arms. Here is the odd counterpart, including the exact count of boundary-size fills. In particular an odd hub can absorb **one dead common port**: the retained mark emits along that arm’s private axis instead.

## Setup and exact budget

All flags are nonzero pure tensors of binary two-dimensional factors, indexed by ternary words. Each arm is a chordless circuit through a common marked word v. Their charts have one shared axis, with disjoint sets of private axes; outside each chart the word is frozen at v. Every original arm admits a minimum fill of one triangle per original boundary flag (as do the hexagons and heptagons here). For arm j, remove v and call the remaining set B_j with n_j flags. Write N=Σ n_j and let m be the number of arms. Put v into the target boundary if m is odd, and leave it out if m is even; this makes the target sum zero. This boundary is chordless: private words on different arms have distance at least two, and each original arm already excludes chords with v. The union need not be a minimal circuit when m>2.

For any chart axis a through v, let s_(j,a) count n_j-triangle partial fills with boundary B_j plus the two other symbols on that axis at v. Call the common-axis port *dead* when its count is zero. If b arms have a dead common-axis port, the exact minimum, even permitting lines outside the union of the charts in the tensor block, is

    N + b + ((m+b) mod 2).

For the lower bound, apply Euler’s contraction onto each arm, choosing independently on each outside factor one of the two binary linear functionals that send the marked vector to one. On chain symbols a word contracts to its projected word or to zero. A line along an excluded coordinate contracts to zero because its two surviving terms coincide; a line on an included coordinate contracts to a line or zero. Count only nonshared lines in each projected arm. Its private boundary is exactly B_j, so at least n_j such lines are needed. At equality each meets one boundary flag and the remaining chain lies on the shared line. The residual chain has even cardinality and tensor sum v, so it is precisely the pair of alternate common symbols. A dead arm therefore needs at least n_j+1.

A private-coordinate line emits a nonshared projected line in at most one arm. A common-coordinate line with nonmarked private symbols in k different arms emits at most k/2^(k−1) in expectation (zero when k=0): projection onto one of these arms requires survival in all the other active arms, each with probability at most one half. This is at most one. Thus a global fill has ≥N+b triangles. Parity of its cardinality equals parity of the target boundary, N+m. The stated lower bound follows. For equality, use a short seam fill for each live arm and a full original fill for each dead one. The latter uses one more triangle and emits v. If m+b is odd, add the single common-axis line to exchange the shared pair for v or vice versa.

## Exact count at the boundary-size floor

At the floor every triangle has exactly one boundary flag. A triangle through an arm boundary cannot vary an axis outside its own chart. Its two outside auxiliaries would both have to be supplied by triangles through other boundary flags. Neither can be supplied by a different boundary in its own arm or by the marked word v: the former would have to match the entire original-arm projection, while the latter has only one changed coordinate. The only other possible contributing arm is the owner of the varied outside axis, and cancellation of the two auxiliary flags would require two boundary flags there differing in just that axis, a chord.

For even m, the floor count is therefore the product of the m common-axis port counts. For odd m there is also the one triangle through v. It can vary the common axis, giving the same product; or it can vary a private axis a of arm j. Then every other arm still emits the shared pair, while j must emit the two private auxiliary words of the marked triangle. It emits no shared-line chain: any such remnant has zero tensor sum, and parity makes it even, so on a three-point line it must vanish. A triangle through v on a wholly unused axis cannot cancel. Hence the number of odd-hub floor fills is exactly

    product_j s_(j,common)
      + sum_j (sum_{private axes a of j} s_(j,a)) · product_{i≠j} s_(i,common).

Different terms fix different marked triangles and cannot double-count a fill.

## Three arms

Use three copies of the three-axis chart, sharing one named axis and with six disjoint private axes. The three-axis root 000 has eight marked hexagons with port counts (1,1,1); it has 28 marked heptagons, four of type (2,2,2) and eight of each permutation of (0,3,3). Use these counts for independent ordered chart choices:

| Number of heptagon arms | All boundary choices | Fills at boundary-size budget exist for | Remaining choices need two more triangles |
|---:|---:|---:|---:|
|0|512|512|0|
|1|1,792|1,792|0|
|2|6,272|5,760|512|
|3|21,952|17,600|4,352|

For three heptagons the minimum is 19 or 21 triangles. The floor count can range from 24 to 108; the exact histogram is in the replay. This example uses seven axes abstractly, not the five-axis depth-123 block. The proof concerns triangle fillings on tensor comparison flags, not prime-gap occurrences.

```js

function grid(s){
 const W=[];
 function go(w,v){if(w.length===s){W.push([w,v]);return;}
 for(let t=1;t<=3;t++)go([...w,t-1],((t&1?v:0)^((t&2?v:0)<<(1<<w.length)))>>>0);}
 go([],1);return W;
}

const W=grid(3),idx=new Map(W.map(([w],i)=>[w.join(""),i]));
const near=W.map(([x])=>W.map(([y])=>x.filter((v,k)=>v!==y[k]).length<=1));
function arms(k){
 const out=[];function dive(j,L,z){if(L.length===k){if(!z)out.push(L.slice());return;}
 for(let i=j;i<W.length;i++)if(L.every(t=>!near[t][i])){L.push(i);dive(i+1,L,z^W[i][1]);L.pop();}}
 dive(1,[0],W[0][1]);return out;
}
function ports(L){
 const es=L.filter(i=>i).map(i=>W[i][0].map((v,k)=>[0,1,2].filter(t=>t!==v).reduce((m,t)=>m^(1<<idx.get(W[i][0].map((w,j)=>j===k?t:w).join(""))),0)));
 const end=[0,1,2].map(k=>[1,2].reduce((m,t)=>m^(1<<idx.get([0,1,2].map(j=>j===k?t:0).join(""))),0));
 const R=[0,0,0];function rec(i,z){if(i===es.length){for(let j=0;j<3;j++)if(z===end[j])R[j]++;return;}
 for(const e of es[i])rec(i+1,z^e);}
 rec(0,0);return R;
}
const H=[6,7].map(k=>arms(k).map(ports));
const types=H.map(L=>{let o={};for(const z of L){const k=z.join("");o[k]=(o[k]??0)+1;}return o;});
function triple(h){
 const g={};let feasible=0,total=0;
 for(const a of H[h>=1?1:0])for(const b of H[h>=2?1:0])for(const c of H[h>=3?1:0]){
 const L=[a,b,c],S=L.map(x=>x[0]);let x=S.reduce((a,b)=>a*b,1);
 for(let i=0;i<3;i++)x+=(L[i][1]+L[i][2])*S.filter((_,j)=>j!==i).reduce((a,b)=>a*b,1);
 g[x]=(g[x]??0)+1;total++;if(x)feasible++;
 }return {h,feasible,total,g};
}
const ans={types,table:[0,1,2,3].map(triple)};if(JSON.stringify(types)!=='[{"111":8},{"222":4,"303":8,"330":8,"033":8}]'||ans.table.map(t=>t.feasible).join()!=="512,1792,5760,17600")throw Error("ports");console.log(ans);

```
