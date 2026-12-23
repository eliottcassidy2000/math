# Exact two-class clone repair transition and Pareto bound

2026-12-23. Extend the [exact weighted diamond reconstruction distance](https://github.com/eliottcassidy2000/math/commit/c4e816a5c8e29996f42ed9d26e61d2b813e92459). The fixed seven-vertex target has marks 0126 0156 0246 1236 0135 0145 0234 0245 1234 1235. Costs are products of the four vertex weights; minimum weighted discrepancy is the exact transitive-clone repair distance when weights are positive integers.

## Theorem: exactly three exceptional pairs

Let only weights at pair a,b be changed to x,y≥1, all others one. For the three pairs inside {0,1,2}, the exact optimum is

    min{ xy+3 min(x,y), 2+2x+2y }.

Every optimum changes four base quartets if min(x,y)<2, and six if min(x,y)>2. At min(x,y)=2 both four- and six-quartet optimizers exist and no other cardinalities win. For each of the other eighteen pairs the exact optimum is 2+x+y, always with four base edits.

In particular merely doubling 0 and 1 gives optimum 10, not 9; four- and six-edit supports tie. Tripling both 1 and 2 gives 14, attained only with six edits (the best four-edit cost is 18). No five-edit repair exists for *any* weights: both target and every actual diamond hypergraph are even on every five-card, and summing the difference over all five-cards counts each marked difference thrice. Thus every distance is even. There are six distinct unweighted nearest supports.

For a discrepancy D, write its size k, individual incidence counts u,v at a,b and joint count z. Its weighted price is k+u(x−1)+v(y−1)+z(x−1)(y−1). Hence for x,y≥1 it suffices to retain coordinatewise-minimal four-vectors (k,u,v,z). Exact census of all 32,768 source/sink-normalized tournaments gives 8,563 distinct supports. For pairs inside {0,1,2} the minimal vectors are (4,1,4,1),(4,4,1,1),(6,2,2,0); for every other pair the only minimal vector is (4,1,1,0). These produce the above formulas immediately. For x≤y the difference of the cheapest four-edit polynomial and six-edit polynomial is (x−2)(y+1), so the threshold is exact. A coordinatewise-dominated vector with strictly larger k cannot tie, including on the boundary x=1.

## Global Pareto bound and small eight-edit example

Of the 8,563 repairs, exactly 2,920 are minimal under inclusion, distributed by size:
```
4:6  6:24  8:138  10:402  12:1038  14:1086  16:226
```
Thus no positive-weight optimum ever requires more than sixteen base edits (even with arbitrary nonproduct positive quartet weights). For independent per-quartet weights this upper bound is sharp: give any chosen 16-edit inclusion-minimal repair weight 1 on its members and 17 off it. Product weights are more constrained; the exact largest possible winning size under product weights is not determined here. An explicit smaller eight-edit example is w=(5,7,3,2,5,1,2): optimum 404, unique support 0125 0156 0245 0356 0456 1235 2345 2356, best four-edit cost 420. This is an exact arithmetic census, not a numerical optimizer's claim.

## Replay

```js
function C(n,k){let o=[];function f(a,i){if(a.length===k){o.push(a);return}
for(let j=i;j<n;j++)f([...a,j],j+1)}f([],0);return o}
const E=C(6,2),Q=C(7,4),H=new Set("0126 0156 0246 1236 0135 0145 0234 0245 1234 1235".split(" "));
const M=new Map();
for(let s=0;s<32768;s++){
 const a=(i,j)=>j===6?1:2*(s>>E.findIndex(e=>e[0]===i&&e[1]===j)&1)-1;
 const d=Q.filter(([i,j,k,l])=>(Math.abs(a(i,j)*a(k,l)-a(i,k)*a(j,l)+a(i,l)*a(j,k))===3)!==H.has([i,j,k,l].join("")));
 M.set(d.map(q=>q.join("")).join(" "),d);
}
const D=[...M.values()];
if(D.length!==8563||D.some(d=>d.length%2)||D.filter(d=>d.length===4).length!==6)throw Error("support census");
for(let [a,b] of C(7,2)){
 let V=new Map();
 for(let d of D){let v=[d.length,0,0,0];for(let q of d){let A=q.includes(a),B=q.includes(b);v[1]+=+A;v[2]+=+B;v[3]+=+(A&&B)}V.set(v.join(),v)}
 let T=[...V.values()],F=T.filter(v=>!T.some(w=>w.some((x,i)=>x<v[i])&&w.every((x,i)=>x<=v[i]))).map(v=>v.join()).sort();
 let expect=b<3?["4,1,4,1","4,4,1,1","6,2,2,0"]:["4,1,1,0"];
 if(F.join("|")!==expect.join("|"))throw Error("coefficient frontier");
}
const qi=new Map(Q.map((q,i)=>[q.join(""),i]));
let R=D.map(d=>({n:d.length,m:d.reduce((b,q)=>b|1n<<BigInt(qi.get(q.join(""))),0n)})).sort((a,b)=>a.n-b.n);
let P=[],counts={};for(let r of R){if(P.some(p=>(r.m&p.m)===p.m))continue;P.push(r);counts[r.n]=(counts[r.n]||0)+1}
if(JSON.stringify(counts)!==JSON.stringify({4:6,6:24,8:138,10:402,12:1038,14:1086,16:226}))throw Error("inclusion frontier");
for(let [w,e] of [[[2,2,1,1,1,1,1],[10,4,6,10]],[[1,3,3,1,1,1,1],[14,6,6,18]],[[5,7,3,2,5,1,2],[404,8,8,420]],[[20,19,17,8,4,2,1],[9842,8,8,10982]]]){
 let best=Infinity,lo=99,hi=0,four=Infinity;for(let d of D){let c=d.reduce((s,q)=>s+q.reduce((p,i)=>p*w[i],1),0);if(d.length===4)four=Math.min(four,c);if(c<best){best=c;lo=hi=d.length}else if(c===best){lo=Math.min(lo,d.length);hi=Math.max(hi,d.length)}}
 if([best,lo,hi,four].join()!==e.join())throw Error("weighted cost")
}
```

Three archive mechanisms: [August gamma–Young row-majorization scout](https://github.com/eliottcassidy2000/math/blob/625a34205a48d9a6b49666a9eaf5f74a51a6ae6e/07-reflections/gmc-product-gamma-young-cover-hazard-order-scout-20260802.md), where termwise dominance can fail; [weighted carry two-length thresholds](https://github.com/eliottcassidy2000/math/blob/625a34205a48d9a6b49666a9eaf5f74a51a6ae6e/research/littlewood-principia-carry-high-cap-first-two-length-thresholds.md), where a second coordinate opens new admissible lengths; [Gilbreath mixed anchor Pareto](https://github.com/eliottcassidy2000/math/blob/625a34205a48d9a6b49666a9eaf5f74a51a6ae6e/research/hadamard-gilbreath-anchor-mixed-pareto-and-erasure-nine.md), where cost weighting changes inclusion/deletion support. The present finite exact frontier uses coefficientwise, not scalar, dominance. This remains a diamond reconstruction theorem and does not settle #151.
