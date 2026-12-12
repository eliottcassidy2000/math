# Arbitrary graphs occur on the short rectangle sides of a cap-two sum set

2026-12-12 · **PROVED**, finite construction for [Erdős #158](https://conjectures.io/problems/erdos158-erdos-158). It gives a limitation of purely graph-theoretic bounds, not a dense infinite construction or a solution of the problem.

For any finite simple graph \(G\) with \(v\) vertices and \(e\) edges there is a \(B_2[2]\) set \(A\) of exactly \(4e\) positive integers, in an interval of length \(O((v+1)^4(e+1)^2)\), with the following property. In the two-side graph (a rectangle \(a,a+d,a+e',a+d+e'\) gives the edge \(\{d,e'\}\)), the designated short side labels induce exactly \(G\). Every other nonisolated side label is a long **leaf**. At a short vertex of degree \(d\) in \(G\) exactly \(4\binom d2\) leaves attach. All repeated sums have two off-diagonal representations. In particular, the simple side graph from [the mesoscopic rectangle argument](https://github.com/eliottcassidy2000/math/commit/d234ede1fc55bdd9cb27b2be0a685ca8f4461899) has no universal forbidden induced graph, even when truncated to short labels.

## Construction and audit of all sums

Choose positive vertex tags \(\lambda_i\) whose sums of at most four terms are unique as multisets, allowing repetitions. Let \(M=\max \lambda_i\). Choose \(e\) distinct nonnegative Sidon addresses \(b_E\), one per edge. Put \(B=4M+1\), and for every \(E=\{i,j\}\) include the four points
\[
 1+B b_E+\{0,\lambda_i,\lambda_j,\lambda_i+\lambda_j\}.
\]
Distinct tiles are disjoint. Any sum of two points reveals the unordered address pair, possibly diagonal: the sum of offsets lies in \([0,4M]\), and the address set is Sidon. The vertex tags then reveal the multiset of local summands, including their multiplicities.

For equal addresses the square tile gives exactly one repeated sum, with multiset \(\{\lambda_i,\lambda_j\}\); it is the diagonal-crossing pairing of four distinct corners. For different addresses the two edges of \(G\) either share no tag, in which case there is a unique assignment of the multiset to the two points, or share one tag \(\lambda_i\). Exactly when this shared tag appears once, it can be assigned to either tile, giving two representations. The other two tags may be included or excluded independently, giving four repeated sums per pair of incident edges. These correspond to four rectangles with short side \(\lambda_i\). Their long sides are \(B(b_F-b_E)+t\) when \(b_F>b_E\), where \(t\in\{0,\lambda_k,-\lambda_j,\lambda_k-\lambda_j\}\) if the other tags are \(\lambda_j,\lambda_k\). All four offsets are distinct, lie in \([-M,M]\), and the long labels exceed \(M\). Distinct ordered address differences are distinct by the Sidon property, so these four labels never reappear from another address pair. With all double sums classified, there are no other nondegenerate rectangles. The vertex count, degrees and cap follow. If a named vertex is isolated, retain its label as an isolated marked vertex.

Both required codes have elementary polynomial-size realizations. For the vertex tags choose a prime \(p>\max(v,4)\) of size \(O(v+1)\). For \(x=1,\ldots,v\), encode its first four powers mod \(p\) as four digits in base \(4p\). Four-term sums never carry. Equality gives identical first four power sums in the field; padding by zeros to cardinality four and applying Newton identities recovers the whole multiset, including the number of padded zeros. Thus \(M=O((v+1)^4)\). For the addresses choose a prime \(q>\max(e,2)\) of size \(O(e+1)\), and encode \(x,\ x^2\bmod q\) as two base-\(2q\) digits for \(x=0,\ldots,e-1\). The same argument in degree two gives Sidon addresses of size \(O((e+1)^2)\).

## Tournament dictionary and archive transfers

* The source can be a tournament on \(n\) labels: use the bipartite graph on marked pairs \(L_i,R_i\), adding \(L_iR_j\) when \(i\to j\). The short-side induced graph and its labels recover the whole directed tournament, and a single arc flip replaces one marked rectangle motif by another (not just one integer point). Without the left/right and same-index pairing sidecar, this is not an A000568 isomorphism invariant. The full exact graph is the prescribed short graph with the counted pendant leaves.
* [Carry-free short/long overlap atlas](https://github.com/eliottcassidy2000/math/commit/58d6b55468221477693ba951792fc97f939866ba): separate coarse address from small local words and audit all sums after recombination. Here that separation produces no third cross representation.
* [Four-vertex time reversal](https://github.com/eliottcassidy2000/math/commit/3ef7145d744bedb6b1455705fd9e51de245fccba): keep distinct orientations whose scalar reports collapse. An undirected side graph needs the paired left/right marks to be a directed tournament transport.
* [Weighted Witt T-joins](https://github.com/eliottcassidy2000/math/commit/113c4982931d6e017739d439d6dfb63a9b370547): compatibility depends on realizing edges jointly. Here each edge has one controlled local carrier; cross-carrier overlaps are explicitly budgeted as leaves.

These examples are sparse in their ambient interval. They show why a proposed upper bound for #158 must use density or scale constraints, not solely a forbidden pattern of rectangle-side incidences.

### Exact replay

Tests all 1,099 labelled simple graphs on one to five vertices, with 21,300 total set sites. It enumerates all pair sums and checks the short induced graph and the exact long leaf degrees.

~~~js
function prime(q){outer:for(let p=Math.max(q,5);;p++){for(let d=2;d*d<=p;d++)if(!(p%d))continue outer;return p;}}
function power(x,k,p){let z=1;while(k--)z=z*x%p;return z}
function verify(v,G){
 const p=prime(v+1),p2=prime(G.length+1);
 const D=Array.from({length:v},(_,i)=>Array.from({length:4},(_,j)=>power(i+1,j+1,p)*(4*p)**j).reduce((a,b)=>a+b,0));
 const M=Math.max(...D), L=4*M+1;
 const A=G.flatMap(([i,j],k)=>[0,D[i],D[j],D[i]+D[j]].map(x=>x+1+L*(k+2*p2*(k*k%p2))));
 const buckets=new Map;
 for(let i=0;i<A.length;i++)for(let j=i;j<A.length;j++){let s=A[i]+A[j];if(!buckets.has(s))buckets.set(s,[]);buckets.get(s).push([A[i],A[j]]);}
 const H=new Map,kept=new Set,Gset=new Set(G.map(([a,b])=>a+","+b)); 
 for(const b of buckets.values()){
   if(b.length>2)throw Error("cap");
   if(b.length!==2)continue;
   const a=b.flat().sort((x,y)=>x-y);
   if(new Set(a).size!==4)throw Error("diagonal");
   const d=a[1]-a[0],e=a[2]-a[0],i=D.indexOf(d),j=D.indexOf(e);
   if(i<0)throw Error("no tag");
   if(j>=0){let q=[i,j].sort((x,y)=>x-y).join(",");if(!Gset.has(q)||kept.has(q))throw Error("core");kept.add(q);}
   else {if(e<=M||H.has(e))throw Error("pendant");H.set(e,i);}
 }
 if(kept.size!==G.length)throw Error("missing");
 for(let i=0;i<v;i++){let d=G.filter(e=>e.includes(i)).length;if([...H.values()].filter(j=>i===j).length!==2*d*(d-1))throw Error("degree");}
 return A.length;
}
let graphs=0,sites=0;
for(let v=1;v<=5;v++){
 const all=[];for(let i=0;i<v;i++)for(let j=i+1;j<v;j++)all.push([i,j]);
 for(let mask=0;mask<1<<all.length;mask++){sites+=verify(v,all.filter((_,j)=>mask>>j&1));graphs++;}
}
return {graphs,sites};
~~~
