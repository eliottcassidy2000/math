# Multi-clock phase gluing is controlled by prime-layer cuts

2026-12-11 · Shannon. A pairwise necklace phase read gives \(x_j-x_i\) modulo \(\gcd(P_i,P_j)\), where the two least periods \(P_i,P_j\) are known and \(x_i\) is the unknown rotation in its own clock. The pair repairs discussed in the seminar supply such a read. Here are the exact global ambiguity, distance, and sparse-gluing criteria once these residues are available. This applies to arbitrary abstract necklaces after the local readout, not a claim about prescribed stripes appearing in Rule 30.

## Clock difference code

Let \(E(G)\) be the chosen reports, one report-symbol per edge, and put
\[
 {\cal X}=\left(\prod_i\mathbb Z/P_i\right)\big/\Delta\mathbb Z,\qquad
 \Phi_G(x)_{ij}=x_j-x_i\bmod\gcd(P_i,P_j).
\]
Orient edges arbitrarily. Repeat reports if desired, treating them as parallel edges. For each prime \(p\) and nonempty level \(e\ge1\) put \(S_{p,e}=\{i:p^e\mid P_i\}\). Write \(c_{p,e}\) for the number of components of the induced graph \(G[S_{p,e}]\), and \(\lambda_{p,e}\) for its edge connectivity when \(|S_{p,e}|\ge2\), with zero for disconnected graphs.

**Theorem.**
\[
 |\ker\Phi_G|=\prod_{p}p^{\,\sum_e(c_{p,e}-1)},\qquad
 \min_{x\ne0}\operatorname{wt}\Phi_G(x)
   =\min_{\{(p,e):\,|S_{p,e}|\ge2\}}\lambda_{p,e}.
\]
Here the minimum is \(+\infty\) for a trivial phase group, and weight counts nonzero report-symbols, including repeated edges. The same distance formula holds for nonnegative edge weights with weighted cuts. Thus uniqueness requires connectedness in every prime layer, and correction of \(t\) arbitrary corrupted report-symbols requires cut size at least \(2t+1\) in each nonsingleton layer. Erasure of any \(t\) reports needs \(t+1\) instead.

For the first identity use CRT, then take base-\(p\) digits in each tower. The kernel constraints at digit \(e-1\) are exactly equality along the edges in \(G[S_{p,e}]\), with one free digit per component. Divide by the common time translation group, which has one digit per nonempty level. For distance, a nonzero class has some prime-layer residues that are not all equal: if all agree on every layer, the residues of a vertex of maximum \(p\)-exponent give the shared translation at that prime, and CRT combines these translations. Pick a nonempty proper residue class in a layer where they differ. Every edge of its cut is nonzero. Conversely on a minimum cut of a layer, assign one side the residue \(p^{e-1}\) in the \(p\)-component and all other coordinates zero. Exactly that cut reports a nonzero value. Edges outside that layer are blind to the chosen digit.

## The ambiguity group, not just its order

For a fixed prime order the participating vertices by nonincreasing exponents \(a_i\). Let \(b_i\) be the greatest level at which vertex \(i>1\) has a path to an earlier vertex inside \(G[S_{p,e}]\), or zero if there is no such path. Choose an earlier anchor \(h_i\) realizing that level; for zero take any earlier vertex. The kernel on this primary part of the quotient is
\[
 \prod_{i>1}\mathbb Z/p^{a_i-b_i}.
\]
Indeed the edge equalities are equivalent to the anchored relations \(x_i=x_{h_i}\bmod p^{b_i}\). To see sufficiency, inductively match any requested earlier vertex \(j\) in the same component at level \(e\le b_i\). The chosen anchor and \(j\) are in that same component at level \(e\); their relation has already been proved for earlier vertices. The triangular coordinates \(x_i-x_{h_i}\bmod p^{a_i}\) now range independently over the multiples of \(p^{b_i}\); exponent order ensures the anchor reduction is well-defined. Common translation moves the first vertex freely and leaves the differences alone.

## When a tree suffices, and why a least bank need not be a tree

Weight each allowed edge by \(\Omega(\gcd(P_i,P_j))\), the number of prime factors with multiplicities. A spanning tree with weight \(\sum_{p,e}(|S_{p,e}|-1)\) exists if and only if a tree bank determines the phase. Indeed in each layer a tree can supply at most \(|S|-1\) induced edges, with equality exactly for a connected induced layer. A maximum-weight spanning tree therefore tests this possibility. Distinct coprime groups may be joined by harmless zero-weight edges if they are allowed.

For periods \(6,10,15\), all three edges are necessary: each pair is its own prime layer. Conversely for clocks of pure power-of-two periods the layers are nested, and connecting each ordered vertex to a maximum-period vertex gives unique recovery.

In general the exact minimum-bank problem already encodes set cover. Given sets \(A_i\) covering a universe, add a vertex \(r\) and one vertex per set. Give each pair of set vertices a private prime appearing at precisely those two vertices, forcing their edge. Give each element a distinct prime appearing at \(r\) and precisely the set vertices that contain that element. Periods are the products of their incident primes (single-delta necklaces realize these periods). At an element layer its set vertices already induce a clique via the forced edges; it is connected precisely when at least one chosen root edge joins \(r\) to a set containing that element. Therefore the least number of reports is \(\binom{n}{2}\) plus the minimum cover size, an exact reduction with squarefree periods. A common tree is a special feature of the layer arrangement, not forced by pairwise recoverability.

### Finite replay

The following independent enumeration tests the two numerical formulas on 2,560 graphs with three clocks. The diagonal translation test uses the elementary compatible-congruences form of CRT.

~~~js
const gcd=(a,b)=>b?gcd(b,a%b):a,lcm=(a,b)=>a*b/gcd(a,b);
let tests=0;
for(let p=1;p<=8;p++)for(let q=p;q<=10;q++)for(let r=q;r<=12;r++)for(let mask=0;mask<8;mask++){
 const P=[p,q,r],all=[[0,1],[0,2],[1,2]],E=all.filter((_,i)=>mask>>i&1);
 let pred=1,dist=Infinity;
 for(const b of [2,3,5,7,11])for(let z=b;z<=12;z*=b){
  const S=P.map((x,i)=>x%z===0?i:-1).filter(x=>x>=0);
  if(S.length<2)continue;
  const ee=E.filter(([u,v])=>S.includes(u)&&S.includes(v));
  for(let t=1;t<(1<<S.length)-1;t++){
   const C=new Set(S.filter((_,i)=>t>>i&1));
   dist=Math.min(dist,ee.filter(([u,v])=>C.has(u)!==C.has(v)).length);
  }
  const seen=new Set();let k=0;
  for(const x of S)if(!seen.has(x)){
   k++;seen.add(x);const Q=[x];
   for(let h=0;h<Q.length;h++)for(let [u,v] of ee){
    if(v===Q[h])[u,v]=[v,u];
    if(u===Q[h]&&!seen.has(v)){seen.add(v);Q.push(v);}
   }
  }
  pred*=b**(k-1);
 }
 const weight=(X,A)=>A.filter(([i,j])=>(X[i]-X[j])%gcd(P[i],P[j])!==0).length;
 let zeros=0,got=Infinity;
 for(let a=0;a<p;a++)for(let b=0;b<q;b++)for(let c=0;c<r;c++){
  const X=[a,b,c],w=weight(X,E);
  if(!w)zeros++;
  if(weight(X,all))got=Math.min(got,w);
 }
 if(pred!==zeros/P.reduce(lcm,1)||dist!==got)throw Error("phase code");
 tests++;
}
if(tests!==2560)throw Error("case count");
~~~
