# Erdős #40: cubic seams amplify sum collisions invisible to pairwise reads

**PROVED.** There are arbitrarily large pairs of finite integer sets with the same size and identical one- and two-coordinate digit laws, but with exponentially different peak sum multiplicities and every fixed collision moment of order greater than one. The examples use Petersen and pentagonal-prism blocks connected through three ports. The sum fibres are exact in a no-carry integer embedding, not just in the address model. These sets are far too sparse for the critical scale in [Erdős #40](https://www.erdosproblems.com/40), which remains open.

## 1. Three ports transfer all collision moments

For a cubic graph \(G\) take addresses in its binary cycle space \(V(G)\), the family of even edge sets, and embed a bit vector \(x\) as \(\sum_e x_e3^{i(e)}\), with \(i(e)\) a distinct index in \([0,|E|-1]\). Let \(r(s)\) count **ordered** representations of the resulting integer \(s\). The same fibre calculation works with bit residues in distinct odd CRT factors, but base three gives actual integer sums without a lift ambiguity.

For a sum of \(x,y\), its digit word fixes \(z=x\mathbin{\triangle} y\) (exactly the digits equal to one) and the common bits elsewhere. An alternate ordered pair differs from \((x,y)\) by swapping a subset of the bits on \(z\), and remains in the code iff that subset is even. Since \(G\) is cubic, \(z\) is a disjoint union of simple cycles; each cycle can be swapped independently and must be swapped as a whole. Hence \(r(s)=2^{c(z)}\), where \(c\) is the cycle count. This specializes the [shortening law](erdos40_overlap_swap_energy_and_linear_address_codes_erdos_20261211.md). Write
\[
 Z_G(q)=\sum_{z\in V(G)}q^{c(z)}.
\]
For any real \(a>1\), \(\sum_s r(s)^a=|V(G)| Z_G(2^{a-1})\), since each \(z\) occurs for exactly \(|V(G)|\) ordered input pairs. The peak is \(2^{\nu(G)}\) with \(\nu(G)\) the maximum number of vertex-disjoint cycles.

A three-port block \(H\) is a cubic graph punctured at a vertex: the three incident edges become half-edges at their surviving ends. A partial even set has boundary either empty or a pair \(S\) of ports. In the second case there is exactly one through-path and a set of disjoint internal cycles. Define \(A_H(S;q)\) to be the sum of \(q^c\) over partial even sets of that boundary, counting internal cycles only. Write \(b_H(S)\) for the maximum internal count. If a cubic base graph \(F\) has one block \(H_v\) at each vertex, reconnect its half-edges according to \(F\). Then exactly
\[
 Z_{F[H_v]}(q)
   =\sum_{D\in V(F)}q^{c(D)}
       \prod_{v\in F} A_{H_v}(D_v;q).
\]
Here \(D_v\) is the port set occupied by \(D\). Cutting an even set in the expanded graph yields those local configurations, and every choice with compatible port sets glues uniquely. Each cycle of \(D\) contributes one more cycle by joining the through-paths. For the peak, replace the product/outer sum by addition/maximum, retaining \(c(D)\): the exponent is \(\max_D[c(D)+\sum_v b_{H_v}(D_v)]\). Thus the same three-port interface has four states for the one-word skeleton and carries all moments. For positive integral \(q\), one can equivalently color each cycle with one of \(q\) colors; the colored through-path has one common color across its two ports.

## 2. Two rooted blocks

Use the usual 5-cycle plus 5-star with five spokes for Petersen \(P\), and two 5-cycles joined by a matching for the pentagonal prism \(T\). Puncture vertex 0 on the first pentagon in each. Order the ports as its two pentagon neighbors, then its spoke neighbor. The entries below are in order empty, pair of pentagon ports, and the two mixed pairs.

| Block | \(A_H(S;q)\) | \(b_H(S)\) |
| --- | --- | --- |
| \(P\) | \(1+15q,\ 14+2q,\ 14+2q,\ 14+2q\) | \(1,1,1,1\) |
| \(T\) | \(1+14q+q^2,\ 14+2q,\ 12+4q,\ 12+4q\) | \(2,1,1,1\) |

For an exact check, enumerate the 64 even edge sets in each unpunctured graph, split by port status, and remove the root cycle from the internal count when the port set is nonempty. The replay below does this with a fundamental-cycle basis, which spans because removing the non-tree coordinates leaves no nonempty even forest. Each port status has 16 configurations: the punctured graph is connected so every port pair can be joined, and the port map from the 64-word code to the four even masks is onto. The replay gives the maxima and polynomial values at \(q=2\). For a pair the maximum is one, so the value at \(q=2\) and the 16 configurations give both coefficients. At the empty status the constant term is one, so the same data determine the polynomial also for degree two.

## 3. Amplification with identical low-order digit data

Take \(F\) to be the prism over an even \(\ell\)-cycle, \(\ell\ge4\), with \(n=2\ell\). Its maximum cycle packing is \(n/4\): it is bipartite and pairing adjacent columns partitions the vertices into disjoint square cycles. Compare expanding every vertex by \(P\) and by \(T\).

For \(P\), every block contributes exactly one to the maximum internal count for any occupied-port status, so the peak exponent is \(n+\nu(F)=5n/4\). For \(T\), an unoccupied base vertex can contribute two, and an occupied one contributes at most one. With \(m\) occupied vertices, the total is at most \(2n-m+c(D)\le2n\), achieved at \(D=\varnothing\). The exact peak multiplicity ratio is therefore \(2^{3n/4}\).

The moment comparison holds simultaneously for every real \(q>1\) with a single port assignment. Orient both \(\ell\)-cycles of \(F\) consistently around their rings. In each \(T\) block assign its spoke port to the outgoing edge of that directed cycle. An occupied vertex has the unchanged value \(14+2q\) only when its outgoing edge is unused by \(D\); call it quiet. If its directed successor were also quiet, that successor would have two unused edges (its incoming and outgoing edges), contrary to being occupied. The successor map is a permutation, so at most \(n/2\) vertices are quiet. Every other vertex gains a factor at least
\[
 \xi(q)=\min\!\left(\frac{1+14q+q^2}{1+15q},\frac{12+4q}{14+2q}\right)>1 .
\]
Term by term, \(Z_{F[T]}(q)\ge\xi(q)^{n/2}Z_{F[P]}(q)\). In particular the additive-energy ratio is at least \((33/31)^{n/2}\).

Both expanded graphs are cubic and 3-edge-connected. A cubic vertex sum of 3-edge-connected graphs is again 3-edge-connected: a cut splitting both punctured shores has at least two internal crossing edges in each shore, as restoring its root on the majority port side adds at most one. A cut splitting only one shore is a cut of an original graph after restoring its root on the other shore's side. A cut between intact shores has size three. Iterate this argument. The base prism and the two blocks before puncturing are 3-edge-connected: for the prisms, a partial cut through both rings has at least two ring edges from each, and if it splits just one ring at least one spoke joins the two sides. For Petersen use the same argument, treating the inner star as its 5-cycle.

Each expansion has \(9n\) vertices and \(27n/2\) edges, so its code dimension is \(9n/2+1\) by the spanning-tree basis. There is no nonzero dual word supported on one or two edges, since the dual is the cut space and the graph is 3-edge-connected. Thus any two distinct bits under the uniform code are independent fair bits, and the two sets have identical single- and pair-coordinate laws after matching their edge indices arbitrarily. This also implies identical two-digit sum laws for independent input pairs. Yet the peaks and all moments separate as above. The size in the box of length \(3^{27n/2}\) scales as its \((\log_3 2)/3\) power up to a constant, not near the \(\sqrt{N}\) scale. The construction disproves sufficiency of these local observations in this address model, not a density conjecture for infinite sets.

## Exact replay

The replay checks the one-block data, independently verifies the gluing count against direct enumeration for both blocks attached to a tetrahedron, and tests the quiet-vertex bound across 672 base cycle words. The arbitrary-size result uses the transfer formula and the successor injection.

```js
const cyc=(n,o=0,step=1)=>Array.from({length:n},(_,i)=>[o+i,o+(i+step)%n]);const matching=(n)=>Array.from({length:n},(_,i)=>[i,n+i]);
const K4=Array.from({length:4},(_,i)=>Array.from({length:i},(_,j)=>[i,j])).flat();
const P=[...cyc(5),...cyc(5,5,2),...matching(5)],T=[...cyc(5),...cyc(5,5),...matching(5)];
const K33=Array.from({length:3},(_,i)=>Array.from({length:3},(_,j)=>[i,3+j])).flat();
const cube=[...cyc(4),...cyc(4,4),...matching(4)];
function words(es,n) {
 const tree=Array.from({length:n},()=>[]), out=[0], parent=Array.from({length:n},(_,i)=>i);
 const root=x=>parent[x]===x?x:root(parent[x]);
 const path=(x,y,p)=>{if(x===y)return 0;for(const [z,k] of tree[x])if(z!==p){const a=path(z,y,x);if(a!==null)return a|(1<<k);}return null;};
 es.forEach(([u,v],i)=>{if(root(u)===root(v)){
  const c=(1<<i)|path(u,v,-1), s=out.length;for(let j=0;j<s;j++)out.push(out[j]^c);
 }else{parent[root(u)]=root(v); tree[u].push([v,i]);tree[v].push([u,i]);}});
 return out;
}
function data(es,n,root=0){const rows=words(es,n), a=Array(8).fill(0), b=Array(8).fill(-Infinity);const idx=es.map(([i,j],k)=>i===root||j===root?k:-1).filter(k=>k>=0);
 const port=m=>idx.reduce((a,k,i)=>a+((m>>k&1)<<i),0);
 const comp=m=>{const p=Array.from({length:n},(_,i)=>i), live=new Set;const find=i=>p[i]===i?i:find(p[i]);es.forEach(([i,j],k)=>{if(m>>k&1){live.add(i);live.add(j);p[find(i)]=find(j)}});return new Set([...live].map(find)).size};
 for(const u of rows){const s=port(u);b[s]=Math.max(b[s],comp(u)-Number(s!==0)); for(const v of rows)if(!(u&v)&&!port(v))a[s]++;}
 const J=rows.reduce((s,u)=>s+rows.filter(v=>!(u&v)).length,0);
 const hist={};for(const u of rows){const c=comp(u);hist[c]=(hist[c]??0)+1;}
 return {a:[a[0],a[3],a[5],a[6]], b:[b[0],b[3],b[5],b[6]], J,peak:Math.max(...rows.map(comp)),hist, words:rows.length};
}
const ck=(b)=>{if(!b)throw Error("mismatch")};
const p=data(P,10),t=data(T,10),k=data(K4,4);
ck(JSON.stringify(p.a)==="[31,18,18,18]"&&JSON.stringify(t.a)==="[33,18,20,20]");
ck(JSON.stringify(p.b)==="[1,1,1,1]"&&JSON.stringify(t.b)==="[2,1,1,1]");
ck(p.J===139&&t.J===149&&p.peak===2&&t.peak===2);
function glue(A,B,n){
 const cuts=e=>e.filter(([u,v])=>u===0||v===0).map(([u,v])=>u||v);
 const u=cuts(A),v=cuts(B),out=A.filter(([u,v])=>u&&v).map(([u,v])=>[u-1,v-1]);
 out.push(...B.filter(([u,v])=>u&&v).map(([u,v])=>[u+n-2,v+n-2]));
 out.push(...u.map((s,i)=>[s-1,v[i]+n-2]));return out;
}
const x=data(glue(P,K4,10),12), y=data(glue(T,K4,10),12);
const calc=(a)=>a[0]*k.a[0]+2*a.slice(1).reduce((s,v,i)=>s+v*k.a[i+1],0);
ck(x.J===309&&y.J===331&&x.J===calc(p.a)&&y.J===calc(t.a));
ck(x.peak===2&&y.peak===3);
let checked=0;
for(const ell of [4,6,8]){
 const G=[...cyc(ell),...cyc(ell,ell),...matching(ell)], rootNext=i=>i<ell?(i+1)%ell:ell+(i-ell+1)%ell;
 for(const z of words(G,2*ell)){
  const live=Array(2*ell).fill(0), use=Array(2*ell).fill(false);
  G.forEach(([u,v],k)=>{if(z>>k&1){live[u]++;live[v]++;if(rootNext(u)===v)use[u]=true;if(rootNext(v)===u)use[v]=true;}});
  const quiet=live.map((x,i)=>x===2&&!use[i]);
  for(let i=0;i<2*ell;i++)if(quiet[i])ck(!quiet[rootNext(i)]);
  ck(quiet.filter(Boolean).length<=ell);checked++;
 }
}
console.log({P:p,T:t,PglueK4:x,TglueK4:y,baseCycleWords:checked});
```
