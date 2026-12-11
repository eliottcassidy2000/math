# Frankl 161: a marked triangle is the seven-deletion obstruction at rank five

In the seven-edge projection, let \(\mathcal G\) consist of 154 rows, with maximum degree 77 and at least two degree-77 points. Let \(W\) be the full degree-77 class. Assume the projected nonempty rows have rank at least three, as in the no-original-triple branch. Let \(U\) be an **inclusion-minimal** rank-five row containing \(W\). These are the assumptions of the local screen; no conclusion about arbitrary larger joint rows or the universal 161 bound is asserted.

**Exact rank-five cut.** Some column of degree at least 74 lies outside \(U\). Unless the proper complement table contains all three vertices and all three edges of a triangle on \(W\), some column of degree at least 75 already lies outside \(U\). The triangle is necessary for seven deletions to be the shortest packet used by this screen, not sufficient.

This extends [the three-deletion conflict graph](https://github.com/eliottcassidy2000/math/blob/88bc900597c8d5d3cc1101592bb3d6f68b886782/05-knowledge/results/frankl161_three_deletion_conflict_graph_erdos_20261211.md) and the [two-witness odd-deletion ladder](https://github.com/eliottcassidy2000/math/blob/f0a9777acddcc19b9157ea2bf5710343ff9ad338/05-knowledge/results/nemenyi_frankl161_two_witness_all_odd_deletion_packets_20261211.md).

## Reduction and exact counts

Let \(C=U\setminus A\) for local rows \(A\subseteq U\). The zero mask stands for \(U\). Proper nonempty subrows have complements of size at most two and, by minimality, each such complement meets \(W\). The possible empty subrow contributes only the full complement; it is kept out of the deletion packet and cannot affect the test, because intersection with it leaves every other complement unchanged.

The restricted complement table is intersection-closed. It contains a disjoint pair of nonzero masks, since otherwise \(U\) is a basis row and deleting it would give 153 rows at cap 76. To test a packet of \(2d+1\) rows for \(d=1,2,3\), remove the corresponding masks, and check:
- the retained table is intersection-closed;
- each marked point of \(W\) occurs in at most \(d\) deleted masks;
- each unmarked point of \(U\) occurs in at most \(d+1\) deleted masks.

The last two requirements make the degrees of all points inside \(U\) at most \(76-d\), even when every unmarked point starts at 76. A point outside \(U\) is unchanged; if all degree-\((77-d)\)-and-higher columns lie in \(U\), the packet gives \(153-2d\) rows at cap \(76-d\), contradicting the [pinned smaller-cap bound](https://github.com/long-mathematics/frankl-union-closed-sets/blob/244d20f886663d1b97aa9b6efa704b4b1afaa2cd/research/finite161/README.md). The intersection test is exact for closure of the entire remaining family because any union representing a deleted row inside \(U\) uses only subrows inside \(U\).

For each fixed labeled \(W\), enumerate all subsets of the allowed nonzero masks, keep just the closed tables with a disjoint pair, and try every packet of size 3, 5 or 7. The columns count the shortest passing packet in the conservative screen above:

| \(|W|\) | Eligible tables | 3 rows | 5 rows | 7 rows |
|--:|--:|--:|--:|--:|
| 2 | 84 | 60 | 24 | 0 |
| 3 | 404 | 292 | 105 | 7 |
| 4 | 1,419 | 1,029 | 357 | 33 |
| 5 | 4,854 | 3,541 | 1,218 | 95 |

All 6,761 tables pass by size seven. Every one of the 135 tables that first passes at seven contains the marked triangle. The pure marked triangle (three singleton masks, three pair masks and zero) is a sharp local example: deleting fewer than seven cannot give a passing odd packet. It is not asserted to extend to a global family. Some seven-row cases have extra edges; deleting the six triangle masks and zero without checking closure is not a general rule.

## Standalone exact replay (Node.js)

~~~js
function census(n,w){
 const full=(1<<n)-1,W=(1<<w)-1;
 const pop=x=>{let c=0;for(;x;x&=x-1)c++;return c};
 const A=Array.from({length:full},(_,i)=>i+1).filter(x=>(x&W)&&pop(x)<=n-3);
 const closed=S=>{const P=new Set(S);return S.every(a=>S.every(b=>P.has(a&b)))};
 let D={};
 for(let m=0;m<1<<A.length;m++){
  const P=A.filter((_,i)=>m>>i&1),S=[0,...P];
  if(!P.some(a=>P.some(b=>!(a&b)))||!closed(S))continue;
  let d=-1;
  for(let dm=0;dm<1<<S.length;dm++){
   const l=pop(dm);if(l%2===0||l<3||l>7)continue;
   const k=(l-1)/2;if(d>=0&&k>=d)continue;
   const loss=new Array(n).fill(0);
   for(let i=0;i<S.length;i++)if(dm>>i&1)for(let j=0;j<n;j++)loss[j]+=(S[i]>>j)&1;
   if(loss.some((c,j)=>c>k+Number(j>=w)))continue;
   if(closed(S.filter((_,i)=>!(dm>>i&1))))d=k;
  }
  if(d<0)throw Error("no packet: "+P);
  if(d===3){
    let triangle=false;
    for(let i=0;i<w;i++)for(let j=i+1;j<w;j++)for(let k=j+1;k<w;k++){
      const a=1<<i,b=1<<j,c=1<<k;
      if([a,b,c,a|b,a|c,b|c].every(q=>P.includes(q)))triangle=true;
    }
    if(!triangle)throw Error("missing marked triangle: "+P);
  }
  D[d]=(D[d]??0)+1;
 }
 return [n,w,D];
}
console.log([2,3,4,5].map(w=>census(5,w)));
~~~
