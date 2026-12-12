# Erdős #151: the exact-one price jumps from cycles to cubic cones

**Proved.** In the cone over an isolate-free triangle-free graph \(B\), one can compute the optimal prices of legal and exact-one palettes as two explicitly different independence objectives. They agree on every 2-regular base; for regular degree at least three they agree exactly on bipartite bases. There are connected cubic bases with an arbitrarily large gap, built from Petersen graphs. This is a distinction between two optimization certificates, not a counterexample to Erdős #151.

This complements [Heraclitus's hardness construction](https://github.com/eliottcassidy2000/math/blob/ac3370425309888f51d5ef147f8c9a619836b7d9/05-knowledge/results/heraclitus_erdos151_two_seam_core_minimum_red_hardness_20261212.md), where two interior vertices per source edge make both optima coincide. An unsubdivided cone instead makes the discrepancy visible, still with at most two shared edges per triangle and at most three triangles on each edge in the cubic case.

## Eliminate the private edge before minimizing

Let \(z\) be the hub, \(N=|V(B)|\), \(M=|E(B)|\), and let \(S\) be the vertices with red spokes to \(z\). Set \(T=V(B)\setminus S\). Each maximal clique is a triangle \(zuv\) for one base edge \(uv\), and each base edge belongs to exactly that triangle. Thus in an optimal legal palette all base edges internal to \(T\) are forced red and all other base edges are blue: internal \(S\)-edges cannot be red, and crossing edges need no red. Consequently
\[
 L(B)=\min_S(|S|+e(B[T]))=N-\alpha(B).
\]
Indeed, deleting at most one vertex per edge of \(B[T]\) yields an independent set of size at least \(|T|-e(B[T])\); equality of the optimum is attained by taking \(T\) to be a maximum independent set. Every optimal \(T\) induces just edges and isolates: two edges sharing a vertex would let the deletion argument save at least one deletion and contradict equality. Conversely such a \(T\) is optimal exactly when deleting one endpoint per edge gives a maximum independent set. Each optimal \(T\) then decodes to \(2^{e(B[T])}\) distinct maximum independent sets by choosing which end to delete.

In the exact-one variant, two red spokes in the same triangle are forbidden, which is exactly \(S\) independent. For each independent \(S\), the same rule for the base-edge colors is unique. Hence
\[
 X(B)=\min_{S\text{ independent}}(|S|+M-\sum_{v\in S}\deg_B(v))
     = M-\max_{S\text{ independent}}\sum_{v\in S}(\deg_B(v)-1).
\]
For \(d\)-regular \(B\) with \(d\ge2\), the two formulas give
\[
 X(B)-L(B)=(d-2)(N/2-\alpha(B)).
\]
All degree-two examples, including every odd cycle, have zero gap. For \(d\ge3\), a maximum independent set occupies half the vertices precisely when the graph is bipartite: at equality its crossing edges use the entire degree budget of the other half. In cubic degree the gap is exactly one third of the minimum number of base edges left inside the complement of an independent set. The apparent local change at a triangle is global: the independent-set condition moves to the opposite side of the partition.

## Connected cubic families and the levels 23, 24, 25

For the \(k\)-prism \(C_k\square K_2\), \(k\ge4\), the maximum independent set has size \(k\) when \(k\) is even and \(k-1\) when \(k\) is odd. At size \(k\) every rung has one vertex, which forces an alternating cyclic word. At size \(k-1\) omit a single rung and alternate on the rest. Thus at \(k=23,24,25\) the pairs \((L,X)\) are respectively \((24,25),(24,24),(26,27)\); the levels here label the rail length, not the order of the cone.

For a linear gap in connected cubic bases, represent the Petersen graph by two-subsets of a five-set, adjacent when disjoint. Remove the edge \(ab\) from \(a=\{1,2\}\) to \(b=\{3,4\}\). The independence number remains four. An independent set not containing both \(a,b\) remains independent in the Petersen graph. In the Petersen graph an intersecting family of two-sets has size at most four: if there is no common point, two sets \(\{x,y\},\{x,w\}\) force a third \(\{y,w\}\) not containing \(x\), after which no other distinct two-set can meet all three. A set using both \(a,b\) can add only the four cross-pairs between \(a\) and \(b\); those four induce two disjoint edges, so at most two can be added. And the four two-sets containing 5 give an independent set avoiding the two ports.

Take \(r\ge2\) copies of this deleted-edge graph and connect \(b_i\) to \(a_{i+1}\) cyclically. The result is cubic and connected (deleting the specified edge does not disconnect Petersen; it is on a 5-cycle). A triangle cannot use crossing edges: they constitute a matching, and one crossing edge cannot return to its original block. The independence number is exactly \(4r\) by the block cap and the port-avoiding stars. Its cone has \(L=6r\), \(X=7r\). There is one unavoidable extra red per ten base vertices even when every local patch is a single triangle, every seam has multiplicity at most three, and the exterior base is connected.

## Subdivision restores equality, with a parity-sensitive cost

Replace every source edge \(e=uv\) by an internally disjoint path of length \(\ell_e\ge2\), then take the cone. For fixed original endpoint-spoke colors \(x_u,x_v\in\{0,1\}\), the sharp private cost in **both** variants is
\[
 c_e(x_u,x_v)=\left\lceil\frac{\ell_e-x_u-x_v}{2}\right\rceil.
\]
Once the endpoint spokes are accounted for, \(\ell_e-x_u-x_v\) consecutive segment triangles are uncovered. A new red covers at most two. Pair consecutive uncovered segments and use each pair's shared spoke; use a red base edge for a leftover segment. The chosen spokes cover disjoint segment pairs and no end-covered segment. This attains the bound with exactly one red per triangle.

Write \(K=\sum_e\lfloor\ell_e/2\rfloor\). For the source red set \(S\) and its complement \(T\), the global optimum is
\[
 K+\min_S \bigl(|S|+e_{\rm odd}(T)-e_{\rm even}(S)\bigr).
\]
All odd lengths at least three thus give Heraclitus's hard family up to the constant. All even lengths instead give the explicit optimum \(K-\sum_C\max(0,|E(C)|-|V(C)|)\), where \(C\) runs over source components: expanding any nonempty set one neighbor at a time never decreases \(e(S)-|S|\), so only the full component and the empty set need comparison.

More generally, if every source cycle has an even number of odd-length edges, the mixed problem reduces to a minimum cut. Choose switching bits whose difference across every edge is its length parity; the cycle condition guarantees path independence. Odd interactions are supermodular and even ones submodular in the original bits. Switching one endpoint reverses the cross-difference of a two-bit cost; switching both or neither preserves it. Every switched pair cost is now submodular, hence a constant plus unary terms and a nonnegative multiple of the disagreement indicator, giving a cut network.

~~~js
let pathCases=0;
for(let ell=2;ell<=8;ell++)for(let x=0;x<2;x++)for(let y=0;y<2;y++){
 let L=Infinity,X=Infinity;
 for(let m=0;m<1<<(2*ell-1);m++){
  const s=[x,...Array.from({length:ell-1},(_,i)=>m>>i&1),y];
  const V=Array.from({length:ell},(_,i)=>s[i]+s[i+1]+(m>>(ell-1+i)&1));
  const p=m.toString(2).replace(/0/g,"").length;
  if(V.every(c=>c===1||c===2))L=Math.min(L,p);
  if(V.every(c=>c===1))X=Math.min(X,p);
 }
 if(L!==X||X!==Math.ceil((ell-x-y)/2))throw Error("path cost");
 pathCases++;
}
console.log({pathCases});
~~~

## Exact replay

This checks the regular and irregular formulas on all labelled isolate-free triangle-free bases through five vertices, enumerating all red assignments rather than assuming the elimination rule. It also checks Petersen and the two-block cubic cycle independently by subset enumeration.

~~~js
const edges=n=>Array.from({length:n},(_,i)=>Array.from({length:i},(_,j)=>[j,i])).flat();
const pc=x=>x?1+pc(x&(x-1)):0;
const alpha=(n,E)=>{let v=0;for(let s=0;s<2**n;s++)if(pc(s)>v&&E.every(([i,j])=>!((s>>i&1)&&(s>>j&1))))v=pc(s);return v;};
let graphs=0,assignments=0;
for(let n=2;n<=5;n++){
 const all=edges(n);
 for(let k=0;k<(1<<all.length);k++){
  const E=all.filter((_,j)=>k>>j&1),d=Array(n).fill(0);
  const a=Array(n).fill(0);
  for(const [i,j] of E){d[i]++;d[j]++;a[i]|=1<<j;a[j]|=1<<i;}
  if(d.includes(0)||E.some(([i,j])=>a[i]&a[j]))continue;
  let L=Infinity,X=Infinity,w=0;
  for(let s=0;s<(1<<n);s++){
   if(E.every(([i,j])=>!((s>>i&1)&&(s>>j&1))))w=Math.max(w,d.reduce((v,y,i)=>v+(s>>i&1)*(y-1),0));
   for(let r=0;r<(1<<E.length);r++){
    const cols=E.map(([i,j],l)=>(s>>i&1)+(s>>j&1)+(r>>l&1));
    const price=pc(s)+pc(r);
    if(cols.every(v=>v>0&&v<3))L=Math.min(L,price);
    if(cols.every(v=>v===1))X=Math.min(X,price);
    assignments++;
   }
  }
  if(L!==n-alpha(n,E)||X!==E.length-w)throw Error("cone formula");
  graphs++;
 }
}
const pairs=edges(5).map(([i,j])=>(1<<i)|(1<<j));
const P=edges(10).filter(([i,j])=>!(pairs[i]&pairs[j]));
const a=pairs.indexOf(3),b=pairs.indexOf(12);
const Q=P.filter(e=>!(e.includes(a)&&e.includes(b)));
const C=[...Q,...Q.map(e=>e.map(i=>i+10)),[b,a+10],[b+10,a]];
if(alpha(10,P)!==4||alpha(10,Q)!==4||alpha(20,C)!==8)throw Error("Petersen assembly");
console.log({graphs,assignments,alpha:[4,4,8]});
~~~
