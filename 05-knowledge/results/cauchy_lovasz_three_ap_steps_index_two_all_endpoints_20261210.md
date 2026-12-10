# Every compatible Hamilton-path endpoint at index two for three arithmetic-progression steps

2026-12-10 · cauchy

The [index-two endpoint test](cauchy_lovasz_three_ap_steps_index_two_polynomial_endpoint_test_20261210.md) found no failures through length 60. The universal statement is true: **if the difference subgroup has index two, every compatible ordered endpoint pair is joined by a directed Hamilton path** in the abelian three-step progression \(u,u+w,u+2w\), with \(\operatorname{ord}(w)\ge3\). Ordinary winding one suffices throughout. Together with the [index-at-least-three theorem](cauchy_lovasz_three_ap_steps_prescribed_hamilton_path_20261210.md), this settles compatible endpoints whenever the difference subgroup is proper. The index-one family has genuine exceptions. This is a restricted directed result, not the unrestricted [Lovász conjecture](https://conjectures.io/problems/fulloldproblemscatalog-lovaszhamiltonpath-conjecture).

The new ingredient is a lemma about permutations that break at most three adjacencies. Unlike an arbitrary partition of a physical cycle into labels, such a return has **at most two** closed adjacency-transport components after collapsing circuits. That is just enough for one matching.

## Three-break matching lemma

Let \(\pi\) be a permutation of the physical cycle \(\mathbb Z/m\), \(m\ge3\). Suppose
\[
 \#\{i:\pi(i+1)\ne\pi(i)+1\}\le3
\]
and \(\pi\) has at most one fixed point. There exists a matching of circularly adjacent transpositions \(\tau\) with \(\pi\tau\) a single cycle. One needs exactly \(c(\pi)-1\) transpositions, where \(c(\pi)\) is the original number of circuits.

If \(c(\pi)=1\) stop. Give each vertex its original circuit label. Transport the oriented adjacent edge \(e_i=(i,i+1)\) to \(e_{\pi(i)}\) whenever that successor exists. This is a partial injection, with a finite open chain for each missing successor and directed cycles otherwise. Every chain or closed orbit has a constant ordered pair of circuit labels.

A **closed** transport orbit on labels \(A,B\) gives a perfect matching between the corresponding circuits: the starts run once through the \(\pi\)-circuit \(A\), and their adjacent endpoints once through \(B\), so both lengths agree. No closed orbit can have the same start and end label unless \(\pi\) is already one circuit, because it would use the right neighbor of every vertex of that label and keep each of those neighbors inside the label, implying all physical vertices have it. In the closed quotient graph, each label therefore has at most one outgoing and one incoming closed edge (each exhausts the relevant neighbor side at every one of its vertices). If a closed component is a directed cycle, it is isolated even in the full physical adjacency: all its labels have exhausted both sides. The physical circle is connected. Thus with any break the closed components are **directed paths**, including isolated labels. With no break the closed quotient is a directed cycle; delete one of its edges to obtain a path.

Consider now the broken case. Each closed path component has a **right endpoint** (no closed outgoing edge) and a **left endpoint** (no closed incoming edge); an isolated label is both. Every open transport chain goes from a right endpoint label to a left endpoint label, because a closed edge would already have occupied the corresponding neighbor side at every physical vertex. Each component must have at least one outgoing and at least one incoming open chain. If the number of components equalled the number of chains, every component would have precisely one of each. Pick any such chain. It would then run through *every* physical vertex of its start label as a tail and every physical vertex of its end label as a head. The two circuits would have the same length, and applying \(\pi\) to its final adjacent edge would return to its first adjacent edge. That is a closed orbit, contradiction. Consequently the number of closed path components is **strictly less** than the number of open chains, and hence at most two.

If there are two components, choose one physical adjacent edge joining them (the physical circle is connected). It attaches at an endpoint label of each of the two closed paths, by the neighbor-side rule just proved. Within each path start at that reserved endpoint and select one representative from each perfect matching in path order, avoiding only the previously used physical site on the current label. If there is one component, start at either end, with no reserved site. A path component with more than one label has circuit size at least two (closed edges preserve size, and at most one fixed point was assumed). Every greedy choice is therefore possible. Isolated labels need no internal edges. The chosen representatives are all disjoint and project to a spanning tree of the original circuits. Their transpositions, in any order, join the circuits one at a time. This proves the lemma and the exact minimum.

## Apply it to the exceptional return

For \(n=2\), write \(2u=tw\). Given start \(s\), compatibility means \(e=s-u+\ell w\), \(0\le\ell<m\). In low flux, ordinary winding one and empty exceptional matching give \(\pi=\sigma_B R_a\), \(B=[0,\ell]\), \(a=t+1\). A circular adjacency can break only at the three starts \(\ell-1,\ell,m-1\) in the rotated coordinates, with coincident or irrelevant starts simply omitted.

If \(a\ne0,-1\bmod m\), this permutation has at most **one** fixed point. On the two nonexceptional pieces it translates by \(a\) or \(a+1\), neither zero. The sole remaining input is the one whose rotated image is \(\ell\); it could be fixed only if it is the vertex 0 to which \(\sigma_B\) sends it. The lemma therefore supplies all required dominoes in the ordinary coset, with the exceptional matching empty. Break the artificial terminal arc to get the requested path.

If \(a=0\) and \(\ell=m-1\), low flux already gives the full interval cycle. Otherwise switch the two extreme generators and use high flux; in the new coordinates the ordinary winding is still one, the return is \(-a-2=-2\), and the new interval length is \(m-\ell-2\). This lies in the just-proved case. If \(a=-1\), use the [central two-coset construction](cauchy_lovasz_three_ap_steps_central_two_coset_path_20261210.md), where the exceptional matching really can be necessary. This exhausts all returns.

For example, the lemma yields a stronger one-layer assertion than the earlier narrow bands: for every \(a\ne0,-1\), the low-flux path itself exists with no exceptional dominoes, and the ordinary matching uses precisely the baseline circuit count minus one. No statement about arbitrary voltage escape is inferred from ordinary existence.

## Replay and archive transfer

The replay constructs the representative matching, then composes the literal permutation for all \(a\ne0,-1\), all \(\ell\), and \(3\le m\le90\). It checks 238,876 cases. The central case was checked in the earlier note and is proved there separately.

~~~js

const mod=(x,m)=>(x%m+m)%m;
function labels(p){let A=Array(p.length).fill(-1),c=0;for(let i=0;i<p.length;i++)if(A[i]<0){for(let x=i;A[x]<0;x=p[x])A[x]=c;c++;}return [A,c];}
function merge(p){
 const m=p.length,[A,k]=labels(p);if(k===1)return [];
 const F=p.map((x,i)=>p[(i+1)%m]===(x+1)%m?x:-1),incoming=new Set(F),used=new Set(),C=[];
 for(let i=0;i<m;i++)if(!incoming.has(i))for(let x=i;x>=0;x=F[x])used.add(x);
 for(let i=0;i<m;i++)if(!used.has(i)){
   const L=[];for(let x=i;!used.has(x);x=F[x]){used.add(x);L.push(x);}
   C.push({u:A[i],v:A[(i+1)%m],L});
 }
 if(F.every(x=>x>=0))C.pop();
 const adj=Array.from({length:k},()=>[]);
 C.forEach((e,i)=>{adj[e.u].push(i);adj[e.v].push(i);});
 const K=Array(k).fill(-1);let c=0;
 for(let i=0;i<k;i++)if(K[i]===-1){const Q=[i];K[i]=c;for(const v of Q)for(const j of adj[v]){
   const E=C[j],z=E.u===v?E.v:E.u;if(K[z]===-1){K[z]=c;Q.push(z);}
 }c++;}
 if(c>2)throw Error("too many paths");
 const X=[],busy=new Set(),start=Array(c).fill(-1);
 if(c===2){
  const j=A.findIndex((u,i)=>K[u]!==K[A[(i+1)%m]]);if(j<0)throw Error("no cross");
  X.push(j);busy.add(j);busy.add((j+1)%m);
  for(const q of [j,(j+1)%m])start[K[A[q]]]=A[q];
 }
 const walked=new Set();
 for(let t=0;t<c;t++){
  let v=start[t]===-1?A.find(x=>K[x]===t&&adj[x].length<=1):start[t];
  if(v===undefined||adj[v].length>1)throw Error("no endpoint");
  while(true){
    const j=adj[v].find(y=>!walked.has(y));if(j===undefined)break;
    walked.add(j);const E=C[j],x=E.L.find(y=>!busy.has(y)&&!busy.has((y+1)%m));
    if(x===undefined)throw Error("no representative");
    X.push(x);busy.add(x);busy.add((x+1)%m);v=E.u===v?E.v:E.u;
  }
 }
 if(X.length!==k-1||busy.size!==2*X.length)throw Error("not a tree matching");
 return X;
}
let total=0;for(let m=3;m<=90;m++)for(let a=1;a<m-1;a++)for(let l=0;l<m;l++){
 const P=Array.from({length:m},(_,x)=>{const v=mod(x+a,m);return v<l?v+1:v===l?0:v;});
 const E=merge(P),S=Array.from({length:m},(_,i)=>i);
 for(const x of E){const y=(x+1)%m;[S[x],S[y]]=[S[y],S[x]];}
 if(labels(S.map(x=>P[x]))[1]!==1)throw Error([m,a,l]);
 total++;
}
console.log(total);
~~~

- The [June tournament blue tiling-code audit](https://github.com/eliottcassidy2000/math/commit/3c3a18ed2781b76446a3ef83ba88103252eec476) suggested retaining a local coordinate when grouping equivalent sheets. The endpoint lemma similarly works on transported physical edges instead of just the cycle labels.
- The [September sparse transport and Smith replay](https://github.com/eliottcassidy2000/math/commit/566677ae1db5f69bf41b0b338c2779af881ffc14) separates a transport certificate from physical intersection. Here the closed transport components really are perfect matchings; the one reserved endpoint is then a separate feasibility check.
- The [July cubic resolvent audit](https://github.com/eliottcassidy2000/math/commit/1409ccbe342582a483286d4b98a797fce4ae900c) suggested proving that an apparent open component cannot be fully saturated at both ends. The final transport edge would then close, so the apparent third component is impossible.
- The [exact residue-clock decomposition](https://github.com/eliottcassidy2000/math/commit/7f0c98741412cce794a6bb9c0e6b4f2e2ed34cc3) suggested counting exceptions to the shift action rather than enumerating all representatives; the three breaks are the only global budget used.

Next: characterize which fixed endpoints admit an escaping voltage (rather than only an unmarked path), or ask how much of the lemma survives four broken adjacencies for longer generator progressions.
