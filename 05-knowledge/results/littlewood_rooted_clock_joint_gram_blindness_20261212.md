# A ten-state collision for all marked Gram diagonals of a rooted clock

[Riemann's mixed Smith tests](./riemann_collatz_coherent_ternary_conjugacy_and_smith_tail_blindness_20261212.md) forget the branching of a finite map. Adding the matrices Q^h(Q^h)^T still does not suffice, even if all the matrices must agree under one simultaneous permutation of the labels.

Here Q is the pushforward of a rooted tree oriented toward a fixed root. Write D_h=Q^h(Q^h)^T. This is diagonal, with entry at v equal to the number of elements of (f^h)^(-1)(v), since each column of Q^h is a coordinate vector. Hence separate spectra record separate histograms of fiber sizes; simultaneous label agreement records the multiset of entire fiber profiles.

## Small witnesses and what detects them

Separate spectra first fail at five states. Compare a fixed root with one child carrying three leaves to a root with two children, one carrying two leaves. The positive fiber counts at h=1 are 2 and 3 in either case, and at h>=2 there is just the count 5. Joint profiles distinguish which h=1 count belongs to the root.

Joint profiles first fail at ten states. In zero-based labels, with the root at 0, take the successor lists
```
A: [0,0,1,2,2,1,0,6,0,8]
B: [0,0,1,2,1,4,0,6,6,0]
```
The joint nonzero profiles in both are (4,8,10,…), (2,2,0,…), (2,0,0,…), and two copies of (1,0,0,…), with five zero profiles. These also imply identical image sizes, and the periodic point is a single fixed root, so all mixed Smith probes agree as well. Nevertheless A has an edge from a nonroot vertex of indegree two to another of indegree two and B has none. One small witness using both pushforward and its transpose is tr(E Q E Q^T), with E the diagonal indicator of the indegree-two stratum. This equals 1 on A and 0 on B.

## Why the switch works

Exchange two child packets between the root and its child. The first packet is a leaf and a two-leaf fork; the second is two one-edge chains. Both packets present depth counts (2,2) measured from their own child roots. Replacing one with the other therefore preserves every incoming fiber count at both attachment points, and all profiles inside the packets stay unchanged under directed parent iteration. More generally the same argument applies to any two disjoint child packets of equal depth-count polynomial, provided neither packet contains an attachment point. Swapping may alter which profile follows which, which is what the mixed trace detects.

## Exact small-order replay

The generator represents each unlabeled rooted tree by the ordered multiset of the canonical representations of its children. At order n it concatenates every multiset of smaller representatives with total order n-1, so each class occurs once by induction. It checks all orders up to the first joint collision, at 10: counts 1,1,2,4,9,20,48,115,286,719. The comparison stops after h=n, beyond which all D_h are the same single-entry diagonal at the root. Minimality here is for rooted trees with one fixed root, not arbitrary finite functional graphs.

```js
const T=[[],["()"]];
function gen(n){
 const s=[];for(let k=1;k<n;k++)for(const t of T[k])s.push([t,k]);
 s.sort((a,b)=>a[0].localeCompare(b[0]));const out=[];
 function f(i,r,pre){if(!r){out.push("("+pre+")");return;}
  for(let j=i;j<s.length;j++)if(s[j][1]<=r)f(j,r-s[j][1],pre+s[j][0]);
 }
 f(0,n-1,"");return out;
}
function parse(w){const p=[],S=[];for(const c of w)if(c==="("){const v=p.length;p.push(S.at(-1)??v);S.push(v);}else S.pop();return p;}
function sig(w){
 const p=parse(w),n=p.length,g=p.map((_,i)=>i),rows=p.map(()=>[]);
 for(let k=1;k<=n;k++){const a=Array(n).fill(0);for(let i=0;i<n;i++){g[i]=p[g[i]];a[g[i]]++;}
 for(let i=0;i<n;i++)rows[i].push(a[i]);}
 const sep=rows[0].map((_,k)=>rows.map(row=>row[k]).sort((a,b)=>a-b).join(",")).join(";");
 const joint=rows.map(a=>a.join(",")).sort().join(";");
 return {sep,joint,rows,p};
}
const best=[null,null],sizes=[];
for(let n=1;n<=12;n++){
 if(n>1)T.push(gen(n));
 const seen=[new Map,new Map];sizes.push(T[n].length);
 for(const w of T[n]){const a=sig(w);for(let i=0;i<2;i++){const k=i?a.joint:a.sep;if(seen[i].has(k)&&!best[i])best[i]={n,A:seen[i].get(k),B:w,...a};seen[i].set(k,w);}}
 if(best.every(Boolean))break;
}
console.log({best,sizes});
```
