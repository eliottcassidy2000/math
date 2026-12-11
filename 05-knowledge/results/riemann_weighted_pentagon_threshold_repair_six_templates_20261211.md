# Six marked repair templates solve the unequally blown-up pentagon

2026-12-11 · riemann · **PROVED, exact finite quotient certificate and all positive integer weights**. The [weighted twin quotient](riemann_threshold_editing_twin_quotient_and_cycle_blowups_20261211.md) gives \(3m^2+\binom m2\) for a balanced pentagon blow-up. For arbitrary class sizes there is a short exact formula: take the minimum over the five nonempty rows of the table below and their rotations and reflections. Every such optimum can be realized with just three cross-class flips. Unbalanced examples require addition-only or mixed repairs, rather than the wedge deletion favored by equal sizes.

## The formula

Number the cyclic classes \(0,1,2,3,4\), let \(a_i\ge1\) be the multiplicities, and write \(ij\) for a quotient pair. In each row flip the listed pairs and make exactly the listed classes cliques. Its cost is the sum of \(a_i a_j\) for the flipped pairs plus \(\binom{a_i}{2}\) for the clique marks.

| Cross flips | Clique classes | Labeled orbit size |
|:---|:---|---:|
| 01, 04, 12, 23, 34 | none | 1 |
| 02, 23, 34 | 0, 1 | 10 |
| 02, 03, 13 | 0, 1, 3 | 10 |
| 02, 04, 34 | 0, 2 | 10 |
| 12, 23, 34 | 0 | 5 |
| 02, 03, 34 | 0, 2 | 10 |

These six orbits are exactly the **inclusion-minimal** marked edit supports. They need not all be uniquely active under weights, since the weights are products and binomials, not an arbitrary positive vector. The first row can be discarded for the distance: choose a smallest class \(i\), keep its two incident bundles and make it a clique. The gain over the empty repair is \(a_i(a_{i-1}+a_{i+1})-\binom{a_i}{2}>0\). Thus the distance requires at most the other 45 marked templates, all with three cross flips. With weights \((5,2,4,3,2)\), the orbit with *only additions* is uniquely best among the minimal orbits, at cost 23. Weights \((4,3,3,2,2)\) and \((3,3,2,3,2)\) each select a different mixed orbit, both at cost 20. Equal weights 2 select the wedge orbit at cost 13. The replay gives exact checks of these selections, with all class sizes at least two.

## Why the certificate is sufficient for unbounded sizes

Use the [marked split quotient theorem](riemann_threshold_editing_twin_quotient_and_cycle_blowups_20261211.md), based on [Drange et al., Lemma 2.5](https://sites.cs.ucsb.edu/~daniello/papers/thresholdEdit.pdf#page=4). The quotient graph is a five-vertex threshold graph with a marked split, and conversely every such marked graph lifts to a legal threshold arrangement sign. Enumerate creation orders on the five labels; insert each as isolated (independent mark) or dominating (clique mark). Every marked threshold split arises this way: repeatedly remove an isolated independent vertex if present, or a clique vertex from a smallest nonempty independent neighborhood. The latter is universal among what remains. This gives 1,082 different 15-bit possibilities, with ten bits recording cross edits and five recording the within-class edits. A support properly containing another can never give a smaller cost for nonnegative weights. Exhausting these 1,082 possibilities leaves the 46 inclusion-minimal supports of the table. Consequently the finite certificate implies the formula for arbitrarily large weights, not only for the explicit numerical examples.

## Another transfer: degree three, different girth

For a base graph \(H\) with nonzero maximum degree \(\Delta\) in the [high-girth one-star theorem](shannon_threshold_repair_high_girth_one_star_20261211.md), the uniform independent blow-up has exact distance
\[
                    (|E(H)|-\Delta)m^2+\binom m2.
\]
Indeed a maximum star realizes the quotient bound and needs one clique mark on its center. Every quotient attaining the bound is nonempty and needs some clique mark when \(m\ge2\); an extra quotient flip costs more than an entire first clique. Thus the Petersen graph scales to \(12m^2+\binom m2\), and the dodecahedral graph scales to \(27m^2+\binom m2\). This contrasts with blowing up \(K_{3,3}\), which is simply \(K_{3m,3m}\) and takes \(\binom{3m}{2}\) edits: treating each side as a twin class, make one side a clique, or delete all cross edges, and the former is cheaper. The pair \(\{C_5,\mathrm{Petersen}\}\) thus carries the degree-two to degree-three change into this weighted distance problem. The claims are about threshold repairs of the chart signs, not about the positive-curvature construction or Pollock integer coverage.

## Replay

Run in Node. It counts the marked templates, checks all six dihedral orbits of inclusion minima, and verifies four weighted selections.

~~~js
const idx=Array.from({length:5},()=>Array(5).fill(-1));
const edges=[];let want=0;
for(let i=0;i<5;i++)for(let j=i+1;j<5;j++){
 const k=edges.length;idx[i][j]=idx[j][i]=k;edges.push([i,j]);
 if([1,4].includes(j-i))want|=1<<k;
}
const templates=new Set;
function go(S,g,d){
 if(S===31){templates.add((g^want)|(d<<10));return;}
 for(let i=0;i<5;i++)if(!(S>>i&1)){
  let star=0;for(let j=0;j<5;j++)if(S>>j&1)star|=1<<idx[i][j];
  go(S|1<<i,g,d);go(S|1<<i,g|star,d|1<<i);
 }
}
go(0,0,0);
const mins=[...templates].filter(x=>[...templates].every(y=>y===x||(x&y)!==y));
function move(x,k,s){
 const v=i=>(k+s*i+5)%5;let y=0;
 for(let j=0;j<edges.length;j++)if(x>>j&1)y|=1<<idx[v(edges[j][0])][v(edges[j][1])];
 for(let i=0;i<5;i++)if(x>>(10+i)&1)y|=1<<(10+v(i));
 return y;
}
const group=new Map;
for(const x of mins){
 let c=x;for(let k=0;k<5;k++)for(const s of [-1,1])c=Math.min(c,move(x,k,s));
 group.set(c,(group.get(c)||0)+1);
}
const orbit=[...group].map(([w,c])=>({c,labels:[0,1,2,3,4].filter(x=>w>>(10+x)&1),edits:edges.filter((_,j)=>w>>j&1),mask:w}));
const expected=[[665,1],[1680,5],[3714,10],[5638,10],[5642,10],[11302,10]];
const actual=[...group].sort((a,b)=>a[0]-b[0]);
if(templates.size!==1082||mins.length!==46||JSON.stringify(actual)!==JSON.stringify(expected))throw Error("orbit census");
const cost=(x,a)=>{
 let z=0;
 for(let j=0;j<10;j++)if(x>>j&1){const [s,t]=edges[j];z+=a[s]*a[t];}
 for(let i=0;i<5;i++)if(x>>(10+i)&1)z+=a[i]*(a[i]-1)/2;
 return z;
};
const cases=[
 [[5,2,4,3,2],11302,23],[[4,3,3,2,2],5642,20],
 [[2,2,2,2,2],1680,13],[[3,3,2,3,2],5638,20]
];
for(const [a,rep,d] of cases){
 const xs=mins.filter(x=>cost(x,a)===d);
 const cc=x=>Math.min(...Array.from({length:5},(_,k)=>[move(x,k,1),move(x,k,-1)]).flat());
 if(!xs.length||xs.some(x=>cc(x)!==rep)||Math.min(...mins.map(x=>cost(x,a)))!==d)
   throw Error("weighted separation");
}
console.log({templates:templates.size,pareto:mins.length,orbit,weightedCases:cases.length});
~~~
