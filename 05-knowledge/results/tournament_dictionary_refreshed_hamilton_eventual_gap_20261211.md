# The switch-refreshed Hamilton gap has an even–odd split

2026-12-11 · Ramanujan · **Proved** for \(n\ge10^6\) (explicit nonoptimized threshold). Small orders 4–8 are independently **finite-exact** below.

For the [switch-refreshed Hamilton walk](tournament_dictionary_switch_refreshed_hamilton_20261211.md) on unlabelled switching classes A049313, take the clock of one uniform ordered-word proposal per unit time. The least positive continuous-time eigenvalue, with and without the further converse quotient, is
\[
\boxed{
\begin{array}{c|c|c}
 &\text{spectral gap}&\text{multiplicity}\\
n\ \mathrm{even}&\dfrac{8(n-2)}{n(n-1)}&1\\[4pt]
n\ \mathrm{odd}&16/n-64/(n)_2+64/(n)_3&2 .
\end{array}}
\]
The winning Walsh support in even order is the cut \(K_{2,n-2}\). In odd order the two winners are a four-cycle and \(K_{2,n-3}\) with an isolated vertex. These are support graphs for observables, not tournament quotient vertices. Both odd winners have exactly the same frequency, not merely the same leading term, despite one support staying bounded and the other growing with \(n\).

## 1. Small parity forces a near-cut normal form

An Eulerian support \(F\) gives eigenvalue \(2p_F\), where \(p_F\) is the probability that a uniform ordered Hamilton path uses an odd number of its edges. Unlabelled multiplicities count signed support orbits whose stabilizer acts trivially on edge orientation parity. Work over \(\mathbb F_2\) on indicator masks for the arguments below.

Let \(\delta\) be the fraction of ordered distinct quadruples whose four-cycle is odd on \(F\). Take \(b=\lfloor n/4\rfloor\) disjoint blocks of four consecutive positions of the word. A block is sensitive when swapping its middle two vertices changes the path parity. The four toggled edges form a uniform four-cycle, and sensitivity is invariant under all \(b\) swaps. The swaps generate uniform orbits of words. In any orbit with a sensitive block exactly half the words have odd parity. Consequently \(2p_F\ge\Pr(Y>0)\) for the number \(Y\) of sensitive blocks.

We have \(\mu=\mathbb E Y=b\delta\). Conditional on the four labels of one block, the sensitive probability for a second block is at most \(\delta(n)_4/(n-4)_4\), simply by restricting the quadruple sample to the remaining labels. For \(n\ge64\) the ratio is less than two, hence \(\mathbb E Y^2\le\mu+2\mu^2\) and
\[
2p_F\ge \frac{\mu}{1+2\mu}.
\]
In particular \(p_F\le 8/n\) implies \(\mu\le32/n\) and \(\delta\le160/n^2\), using \(b\ge n/5\).

Choose an anchor \(a\) for which the fraction of odd four-cycles through \(a\), counted in a fixed position of the ordered quadruple, is at most \(\delta\). On edges of the complete graph away from \(a\), assign triangle bits \(t_{ij}=F_{ai}+F_{aj}+F_{ij}\). On uniformly chosen adjacent distinct edges, disagreement of these two bits is the anchored four-cycle test and occurs with probability at most \(\delta\). For disjoint edges \(ij,kl\), compare through a random bridge joining one endpoint of each edge. Each of the two comparisons is a uniform adjacent pair, by relabeling symmetry; hence disagreement is at most \(2\delta\). Equal edges agree. The minority proportion of the triangle bits is at most their disagreement probability on independent uniform edges, because \(2q(1-q)\ge q\) for \(q\le1/2\).

Write \(\epsilon\) for a majority triangle bit, and define the cut by signs \(s_i=F_{ai}\) for \(i\ne a\) and \(s_a=\epsilon\). It follows that
\[
 F=G\oplus\partial_{\mathrm{cut}}S\oplus\epsilon K_n,\qquad
 m=|E(G)|\le 2\delta\binom{n-1}{2}\le160.
\]
Here \(\partial_{\mathrm{cut}}S\) is the set of all edges crossing \(S\); \(G\) has no edges touching the anchor and the other edges of \(G\) are exactly the minority triangle bits. This is a stability result on arbitrary masks before imposing the Eulerian or signed orbit tests.

## 2. Eulerianity and the stabilizer choose the extremizers

Write \(\operatorname{odd}(G)\) for the set of vertices of odd degree in \(G\). The cut degree parity at \(v\) is \(n\,s_v+|S|\), and a path meets the cut oddly exactly when one endpoint belongs to \(S\).

* **Odd \(n\).** The complete graph is Eulerian, and the cut condition forces \(S=\operatorname{odd}(G)\) up to replacing \(S\) by its complement. Use the representative with \(s=|S|\le2m\). The complete graph contributes the even number \(n-1\) to the path. For a surviving signed orbit one must in fact have \(\epsilon=0\): two vertices untouched by \(G\) and outside \(S\) are interchangeable, and when \(\epsilon=1\) their transposition reverses orientation parity. For any transposition stabilizing a support, its orientation sign is negative precisely when the swapped vertices are adjacent in the support: other moved edges occur in two-cycles with positive sign product.
* **Even \(n\).** The cut and complete graph have constant degree parity \(|S|\) and \(1\), respectively. Since \(G\) has untouched vertices, it must be Eulerian and \(|S|\equiv\epsilon\bmod2\). An odd complete-graph contribution would give \(p_F\ge 1-n/(2(n-1))-2m/n>8/n\) in the stated range: a cut is crossed by the endpoints with probability at most \(n/(2(n-1))\), and the chance of meeting \(G\) is at most \(2m/n\). Thus \(\epsilon=0\), and we take \(s=|S|\le n/2\) by complementing the cut if necessary. Its endpoint crossing probability is at least \(s/n\), so \(p_F\le8/n\) gives \(s\le 8+2m\le328\).

In both cases use the parity of the sum of \(m\) edge-use indicators and two indicators for the endpoint slots lying in \(S\). Its mean count is \(2(m+s)/n\). Two specified edges are jointly used with probability at most \(4/(n)_2\) by the path-block rule; an edge and a specified endpoint slot in \(S\) have joint probability at most \(2s/(n)_2\) by conditioning on the endpoint; both endpoint slots have probability \(s(s-1)/(n)_2\). Comparing parity to its count using the second factorial moment gives
\[
 \left|p_F-\frac{2(m+s)}n\right|
 \le \frac{4m(m-1)+8ms+2s(s-1)}{n(n-1)}
 \le\frac{736112}{n(n-1)}<\frac1n .
\]
The gap candidates below have \(p_F\le4/n\) in even order and \(p_F\le8/n\) in odd order, so this error separates the possible integer values of \(m+s\).

For even \(n\), no nonconstant support has \(m+s<2\): \(G\) is Eulerian and \(s\) is even. Equality requires \(G\) empty and \(s=2\), giving \(K_{2,n-2}\) and the exact probability \(4(n-2)/(n(n-1))\). The two parts have different sizes and may be consistently oriented from the smaller part.

For odd \(n\), \(s=|\operatorname{odd}(G)|\). The only nonempty possibilities with \(m+s<4\) are one edge (then \(s=2\)) or a triangle (then \(s=0\)). The former has adjacent interchangeable endpoints even after adding their cut; the latter has adjacent interchangeable triangle vertices. Both are rejected by the orientation sign. The two cases at \(m+s=4\) are a four-cycle with \(s=0\), or a two-edge wedge \(a-b-c\) with \(S=\{a,c\}\). Adding the latter cut produces \(K_{2,n-3}\) and isolated \(b\). Both signed orbit sums survive: the bipartite orientation does so as above, and every reflection of a cyclically oriented four-cycle reverses four edges, while rotations preserve all orientations. The supports are nonisomorphic in the stated range. All three winning types, including the even one, have even degree in the Walsh grading, so survive converse merging.

## 3. The sparse and macroscopic odd supports have the same frequency

The four-cycle has \(p_4=8/n-32/(n)_2+32/(n)_3\) by the [linear-forest transfer](tournament_dictionary_switch_refreshed_hamilton_20261211.md). For the wedge-plus-cut, condition on the position of \(b\). An endpoint \(a\) or \(c\) contributes one precisely when its position is an end of the word XOR a neighbor of \(b\) in the word. Among the \(n-1\) positions available to \(a,c\), there are two such positions when \(b\) is at or next to a word endpoint (four choices of \(b\)'s position), and four otherwise. Exactly one of \(a,c\) must hit these positions. The result is
\[
 \frac{16(n-3)+8(n-4)(n-5)}{n(n-1)(n-2)}
   =8/n-32/(n)_2+32/(n)_3.
\]
Thus the near-cut normal form and signed group quotient together give the exact gap, not just an upper bound from a test function.

**Inheritance and limits.** [S74's Paley11 geodesics](session74_eleven_mechanisms_20261027/session74-root/FINAL_FINDINGS.md) use the *literal* legal move and warn against transferring this gap to that walk or to graph distances. [S146's attachment rank](session146_carrier_primegame_20261103/carrier10_upper/PROOF.md) motivates retaining parity and endpoints when a path context is compressed. [S241's faithful arithmetic chart](session241_prime_relations_20261110/README.md) likewise distinguishes an invariant-preserving representation from arbitrary inverse target placement. Here the symmetry sign and the endpoint cut determine precisely what survives. The proof gives neither a cutoff for this chain nor a quantitative gap for the literal or unweighted simple metagraph. The finite census already refutes simply dropping the order threshold: at seven the minimum odd-intersection count is \(2304\) out of \(5040\), below the candidate \(2688\). A sharper stability estimate or classification of finite exceptions is a next test.

## Finite exact replay (Node JS, orders 4–8)

The path translation is recorded in the binary coordinates dual to the Eulerian supports. A Walsh transform evaluates all supports, then signed adjacent-transposition orbits give the unlabelled spectra. Minimum odd counts by order are \(16,64,352,2304,17280\); the winning orbit in each of these five orders is unique and converse-even.

```js
const assert=(b,s)=>{if(!b)throw Error(s)};
function census(n){
 const vn=n-1, B=vn*(vn-1)/2, N=1<<B;
 const es=[], ids=Array.from({length:n},()=>Array(n).fill(-1));
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
   ids[i][j]=ids[j][i]=es.length; es.push([i,j]);}
 // Remap: keep nonanchor edges in the low B bits.
 const order=es.filter(([i,j])=>j<vn).concat(es.filter(([i,j])=>j===vn));
 order.forEach(([i,j],k)=>{ids[i][j]=ids[j][i]=k;});
 const chars=new Int32Array(N), freq=new Int32Array(N), word=[];
 function visit(S){
  if(word.length===n){
   let x=0, a=0;
   for(let j=1;j<n;j++){
    const u=word[j-1],v=word[j];
    if(u===vn||v===vn)a^=1<<Math.min(u,v);
    else x^=1<<ids[u][v];
   }
   for(let i=0;i<vn;i++)for(let j=i+1;j<vn;j++)
    if(((a>>i)^(a>>j))&1)x^=1<<ids[i][j];
   freq[x]++; return;
  }
  for(let v=0;v<n;v++)if(!(S>>v&1)){word.push(v);visit(S|1<<v);word.pop();}
 }
 visit(0);
 const fac=freq.reduce((a,b)=>a+b,0);
 for(let k=1;k<N;k*=2)for(let i=0;i<N;i+=2*k)for(let j=i;j<i+k;j++){
   const x=freq[j],y=freq[j+k];freq[j]=x+y;freq[j+k]=x-y;}
 // Sign propagation for S_n adjacent transpositions. Only a swapped pair
 // can reverse reference orientation for a transposition of consecutive labels.
 const trans=Array.from({length:n-1},(_,i)=>order.map(([u,v])=>{
   const sw=x=>x===i?i+1:x===i+1?i:x;
   return 1<<ids[sw(u)][sw(v)];
 }));
 const parityBits=order.map(([u,v])=>((1<<u)^(1<<v))&((1<<vn)-1));
 for(let x=1;x<N;x++){const b=x&-x;chars[x]=chars[x-b]^parityBits[31-Math.clz32(b)];}
 const visited=new Int8Array(N), low=N-1, out={};
 let best=fac, wins=[], bestEven=fac, winsEven=[];
 for(let x=1;x<N;x++)if(!visited[x]){
   const q=[x];let ok=true;visited[x]=1;
   for(let j=0;j<q.length;j++){
    const y=q[j],full=y|(chars[y]<<B);
    for(let i=0;i<n-1;i++){
     let z=0;
     for(let t=full;t;){const b=t&-t;t^=b;z|=trans[i][31-Math.clz32(b)];}
     z&=low;
     const sg=visited[y]*(full>>ids[i][i+1]&1?-1:1);
     if(!visited[z]){visited[z]=sg;q.push(z);}
     else if(visited[z]!==sg)ok=false;
    }
   }
   if(!ok)continue;
   const w=(fac-freq[x])/2;assert(w>0,"unlabelled nonconstant");
   const full=x|(chars[x]<<B);let deg=Array(n).fill(0),m=0;
   for(let t=full;t;){const b=t&-t;t^=b;const [a,c]=order[31-Math.clz32(b)];deg[a]++;deg[c]++;m++;}
   const shape=deg.sort((a,b)=>a-b).join(",");
   if(w<best){best=w;wins=[];} if(w===best)wins.push(shape);
   if(m%2===0){if(w<bestEven){bestEven=w;winsEven=[];}if(w===bestEven)winsEven.push(shape);}
 }
 return {n,fac,best,wins,bestEven,winsEven};
}
for(let n=4;n<=8;n++)console.log(census(n));
```
