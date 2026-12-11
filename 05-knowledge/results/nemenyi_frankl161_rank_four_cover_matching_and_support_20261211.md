# Frankl 161: a matching decoder and a ten-coordinate support bound

Work in the [two-witness rank-four packet branch](https://github.com/eliottcassidy2000/math/blob/27dcc9945f93371f4403786f74f6f19641783f56/05-knowledge/results/nemenyi_frankl161_rank_four_joint_row_packet_cover_20261211.md): the seven-edge projection has 154 rows, exactly two degree-77 columns \(W=\{u,v\}\), and minimum nonempty rank at least three. The exterior graph \(\Gamma\) has an edge \(e=\{a,b\}\) precisely when \(W\cup e\) is a projected row. An edge forces the three-row packet on \(e\), with witness traces \(10,01,11\). Retaining a packet's top means restoring the \(11\) row after initially deleting it.

**Results.** The witness-edge graph has at most ten nonisolated exterior vertices. At ten, it is five disjoint edges; at nine, it is one two-edge path and three disjoint edges. Separately, the search over packets with exactly one top unrestored reduces to ordinary maximum matching. This is a branch screen, not a new universal lower bound.

## 1. Closure expands the graph into a three-layer table

Let \(\mathcal L\) be the set of all distinct nonempty unions of edges of \(\Gamma\), viewed as vertex sets. For every \(S\in\mathcal L\), the three rows \(S\cup\{u\},S\cup\{v\},S\cup W\) belong to the projection, by union closure applied separately to each of the three forced traces. Thus \(2|\mathcal L|\le77\), or \(|\mathcal L|\le38\). An exterior point \(a\) likewise costs at least \(3|\{S\in\mathcal L:a\in S\}|\) of its degree. Equivalently, \(\mathcal L\) consists of the nonempty vertex subsets with no isolated vertex in their induced graph: union all induced edges for the reverse direction.

Take an inclusion-minimal edge cover of the nonisolated vertices. It is a spanning star forest: an edge with neither endpoint a leaf could be removed. If the forest has \(f\) edges, its \(2^f-1\) nonempty edge selections give distinct vertex unions because every forest edge has a private leaf. Therefore \(f\le5\) and the exterior support has at most ten vertices.

At ten vertices the cover must be a perfect matching. An extra edge joins two distinct matched pairs and yields one new type with both pairs incomplete, times the eight independent choices on the other three matched pairs. This gives at least \(31+8=39\) vertex unions, which is impossible. At nine the cover must be one two-edge path and three isolated matched edges. Closing the two-edge path into a triangle generates the leaf pair times eight independent choices. Joining distinct matched edges generates a partial trace on each, times eight independent choices in the other two components. Joining the path to a matched edge generates two new types on those components (use the extra edge alone, or add the matched edge); both leave a singleton on the path component. The two other matched edges multiply these by four. In each case an extra edge would again give at least 39 unions.

## 2. Exact matching test for many restored tops

Select \(d\ge1\) distinct edges and keep just one distinguished top, at edge \(e_*\), deleted; restore all \(d-1\) other tops. This deletes \(2d+1\) rows. Each witness loses exactly \(d+1\), and an unmarked point \(a\) loses \(2m_a+\mathbf 1_{a\in e_*}\), where \(m_a\) counts selected incident edges. Thus the target cap is \(c=76-d\), and the minimum required selected degree at \(a\) is
\[
q_a=\max\left(0,\left\lceil\frac{\deg_{\mathcal G}(a)-c-\mathbf1_{a\in e_*}}{2}\right\rceil\right).
\]

Fix \(e_*\), remove it from \(\Gamma\), forming \(\Gamma'\), and set \(b_a=\max(0,q_a-\mathbf1_{a\in e_*})\). The remaining \(d-1\) selected edges must have degree at least \(b_a\) at every vertex. Equivalently, the **unselected** edges are a set of size \(|E(\Gamma)|-d\) with degree at most
\[
 \operatorname{val}_{\Gamma'}(a)-b_a
\]
at each \(a\). Negative capacities reject immediately, including high-degree columns outside the graph. Otherwise compute a maximum-cardinality edge set with these vertex capacities. If its size reaches the target, trim it to that size and take its complement. This gives exactly the admissible packet certificates for the specified restoration pattern, including a constructive witness.

For completeness, the capacitated maximization reduces to ordinary matching. Make \(b\) copies of a vertex of capacity \(b\). For each edge \(ab\), add two private nodes joined to each other, with one attached to all copies of \(a\) and the other to all copies of \(b\). In a maximum matching a gadget with one external edge can replace it by its internal edge at the same cardinality; one with neither external edge uses its internal edge. So the maximum size is the number of gadgets plus the maximum number of doubly external gadgets, precisely the required cardinality. This is a polynomial test over the choices of \(d,e_*\); it does not purport to decide every other pattern of restored tops.

## Standalone primal/dual replay

The control compares the direct selected-edge degree test against the unselected-edge capacity test on 3,815 small instances (enumerating subsets in both tests rather than calling a matching package).

~~~js
function check(){
 let seed=1234567,tests=0;
 const rnd=n=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return (seed>>>8)%n;};
 const pop=x=>{let r=0;for(;x;x&=x-1)r++;return r};
 function deg(n,E,m){const x=Array(n).fill(0);E.forEach(([u,v],i)=>{if(m>>i&1){x[u]++;x[v]++;}});return x;}
 for(let n=2;n<=6;n++)for(let rep=0;rep<80;rep++){
  const E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(rnd(3)===0)E.push([i,j]);
  if(!E.length)continue;
  const full=(1<<E.length)-1,all=deg(n,E,full);
  const D=Array.from({length:n},()=>73+rnd(4));
  const inc=(i,v)=>Number(E[i].includes(v));
  for(let d=1;d<=E.length;d++)for(let e=0;e<E.length;e++){
   const needs=D.map(x=>Math.max(0,x-(76-d)));
   const b=needs.map((x,v)=>Math.max(0,Math.ceil((x-inc(e,v))/2)-inc(e,v)));
   const caps=b.map((x,v)=>all[v]-inc(e,v)-x);
   let direct=false,dual=false;
   for(let m=0;m<=full;m++){
    if((m>>e&1)&&pop(m)===d)
     direct ||= deg(n,E,m).every((x,v)=>2*x+inc(e,v)>=needs[v]);
    if(!(m>>e&1)&&pop(m)===E.length-d)
     dual ||=deg(n,E,m).every((x,v)=>x<=caps[v]);
   }
   if(direct!==dual)throw Error("decoder mismatch");
   tests++;
  }
 }
 return tests;
}
console.log(check());
~~~
