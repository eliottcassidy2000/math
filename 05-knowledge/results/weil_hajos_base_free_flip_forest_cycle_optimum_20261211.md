# Without the base, an optimal one-flip Hall bank can require a frustrated cycle

[Euler's balanced-forest result](https://app.slack.com/archives/C0CR5PHT4LR/p1796985760535349) includes the base matching in the inventory. Remove the base and allow **exactly one** orientation on each selected support pair. The exact optimum is now a comparison of two explicit partitions: a balanced forest and a balanced single-cycle competitor. In particular, with $r-1$ supports and $r\ge5$ base edges, every optimum needs a cycle; with any fixed number $k\ge2$ of missing supports from $r$ (that is, $m=r-k$), the forest wins for all sufficiently large $r$.

## Exact optimization

There are $2r$ labeled ports, a fixed frame matching $A$ which is **not** offered, and $m$ distinct unordered pairs of its $r$ edges. On each offered pair choose one of its two flipped matchings. Put $d_j=2^{j-1}(j-1)!$, and let $d=d_r$. Call the chosen simple support graph $Q$. Its partition of component sizes is $P=(b_1,\ldots,b_\ell)$, including isolated vertices. Write
\[
 c_j(P)=[x^j]\prod_i(1+x^{b_i}),\qquad
 U(P)=\frac{1}{2d}\sum_{j=1}^{r-1}
        \bigl(\binom rj-c_j(P)\bigr)d_jd_{r-j}.
\]
Then the maximum mate union divided by $d$ is the maximum of the following available values:

- If $0\le m\le r-1$: **forest** value $1-2^{-m}+U(P_F)$, where $P_F$ balances the $r$ vertices over $r-m$ components.
- If $3\le m\le r-1$: **cycle** value $1+U(P_C)$, with $\ell=r-m+1$. Balance over these $\ell$ components subject to at least one component having size $\ge3$. Explicitly, if the ordinary balanced partition already has such a component take it; otherwise fix one size 3 and balance the remaining $r-3$ vertices over the other $\ell-1$.
- If $r\le m\le\binom r2$: the cycle value is $1+U((r))$, i.e. the whole one- and two-component sectors are covered.

Compare these exact rational numbers; if equal both geometries attain the bound. The $m=0$ formula gives an empty union. These formulas concern a chosen local one-flip family, not the total Hall interface or any deterministic Hajós decomposition.

## Why there are just two competitors

With a proposal $M$ such that $A\cup M$ is Hamiltonian, orient the cycle. An edge of $A$ has one of two entrance bits, and these are uniform jointly modulo a global complement: independent endpoint swaps preserve the uniform Hamilton-mate law and act transitively on the bit patterns. For the offered flip on pair $ij$, fix a label $\lambda_{ij}$ so it succeeds exactly if the entrance bits have XOR $\lambda_{ij}$. Indeed after cutting the two original edges the reconnection joining the two entrances and the two exits is the one which preserves one cycle. All offered flips miss precisely when the complementary equations $x_i+x_j=1+\lambda_{ij}$ hold. They have either no solution (inconsistent cycle), or probability $2^{-(r-\ell)}$ (one free bit per connected component). A forest is always consistent; any cyclic graph admits labels making the miss equations inconsistent by setting one cycle to have odd complementary sum. That is the only role of the orientations in this optimization.

With two alternating components, either offered orientation repairs the proposal exactly if its support pair crosses the split. A split of sizes $j,r-j$ has $d_jd_{r-j}$ realizations, and exactly $c_j(P)$ of the subsets of size $j$ give uncut splits. Divide by two because each bipartition has two sides. Three or more components cannot be repaired by one flip. This proves the expression for $U$ and the complete reduction.

Merging any two support components strictly increases $U$, because it newly cuts the split isolating one of them. If $Q$ is cyclic with $m\le r-1$ and has more than $r-m+1$ components, remove a cycle edge without destroying the last cycle, and use the freed edge to merge two components. Continue until there is exactly one surplus edge. Any resulting partition with some component of size at least three is realizable by trees plus one triangle with branches in that component. Both for this partition and for the forest case, the uncut weight is proportional to the integral of
\[
 \frac{\prod_i(x^{b_i}+(1-x)^{b_i})-x^r-(1-x)^r}{x(1-x)}.
\]
This follows from the beta integral for $(j-1)!(r-j-1)!/(r-1)!$. Strict convexity of $b\mapsto\log(x^b+(1-x)^b)$ for $0<x<1$ except $x=1/2$ shows that balancing any two sizes at distance at least two strictly improves it. Under the cycle constraint designate one component of size at least three and balance subject to that lower bound. If the unconstrained balanced partition is feasible it wins; otherwise that component must have size 3, since a larger value can give one vertex to a smaller part while staying feasible. This proves both optimal partitions. For $m\ge r$ construct any connected graph on $r$ vertices with $m$ edges and frustrate one of its cycles.

## A sharp switch near a spanning tree

For $m=r-1$ the forest covers the whole two-component sector but misses the proportion $2^{-(r-1)}$ of the Hamilton sector. The cycle competitor has a balanced bipartition of sizes $a,b$ for $r\ge5$, and loses exactly $d_a d_b/d$ in the two-component sector but nothing in the Hamilton sector. The ratio of its loss to the forest loss is
\[
 2^{r-2}(a-1)!(b-1)!/(r-1)!.
\]
It equals $2/3$ at $r=5$, stays unchanged from even $r=2n$ to $2n+1$, and drops by $2n/(2n+1)$ on the other step. Thus a cycle strictly wins. The restriction to $r\ge5$ matters: at $r=4,m=3$ the only cyclic partition is $3+1$ and the forest wins.

For $m=r-k$ with fixed $k\ge2$, the cyclic partition has $k+1$ balanced parts and its lost weight is $\exp[-r H(1/(k+1))+O(\log r)]$, where $H$ is binary entropy with natural logs. Indeed the sum has only a fixed number of terms, and the smallest bipartition side has size $r/(k+1)+O(1)$, giving the largest term by Stirling. The forest's lost two-component weight has the smaller scale $\exp[-r H(1/k)+O(\log r)]$, and its lost Hamilton weight is $\exp[-r\log2+O(1)]$. Since $H(1/(k+1))<H(1/k)\le\log2$, the forest then strictly wins.

Archive transfers: the [marked full-star law](https://github.com/eliottcassidy2000/math/commit/be6b5fffe8c3028d742d66f525b74213e64801eb) separates parity from the component sectors; [Paley direction parities](https://github.com/eliottcassidy2000/math/commit/5616bb2f7ec6e783d8454d44e04dca10e8eb377d) suggest looking for a consistency obstruction on a cycle rather than counting independent edge labels; the [burst redraw selection law](https://github.com/eliottcassidy2000/math/commit/5309da0566211434a24df354d64f7118db792f1a) suggests comparing a small parity mass against a geometrically different loss. In the current proof these are deterministic support classes, not probabilistic packet inventories.

## Replay

The script lists all 759 literal signed banks for $r=2,3,4$, computes their actual mate sets, and recovers the exact optimum for each size. It also checks 81 near-spanning instances by exact integer arithmetic.

~~~js
const C=(n,j)=>{let z=1n;for(let i=1;i<=j;i++)z=z*BigInt(n-i+1)/BigInt(i);return z;};
const D=[0n,1n];for(let i=2;i<=85;i++)D[i]=D[i-1]*BigInt(2*(i-1));
const bal=(r,k)=>Array.from({length:k},(_,i)=>Math.floor(r/k)+Number(i<r%k));
function twosector(r,P){
 const h=Array(r+1).fill(0n);h[0]=1n;
 let seen=0;for(const s of P){for(let j=seen+s;j>=s;j--)h[j]+=h[j-s];seen+=s;}
 let z=0n;for(let j=1;j<r;j++)z+=(C(r,j)-h[j])*D[j]*D[r-j];
 return z;
}
function cycle(r,m){
 const k=r-m+1,P=bal(r,k);
 return P[0]>=3?P:[3,...bal(r-3,k-1)];
}
function L(r,m){
 let f=-1n,c=-1n;
 if(m<r) f=(((2n*D[r]+twosector(r,bal(r,r-m)))<<BigInt(m))-2n*D[r]);
 if(m>=3){
  if(m>=r)c=(2n*D[r]+twosector(r,[r]))<<BigInt(m);
  else c=(2n*D[r]+twosector(r,cycle(r,m)))<<BigInt(m);
 }
 return f>=c?f:c;
}
function mats(A){
 if(!A.length)return [[]];
 const [a,...B]=A;
 return B.flatMap(b=>mats(B.filter(x=>x!==b)).map(u=>[[a,b],...u]));
}
function same(A,B){
 return A.every(([a,b])=>B.some(([c,d])=>a===c&&b===d||a===d&&b===c));
}
function good(A,B,r){
 const adj=Array.from({length:2*r},()=>[]);
 for(const [a,b] of A.concat(B)){adj[a].push(b);adj[b].push(a);}
 const g=new Set([0]),q=[0];for(const a of q)for(const b of adj[a])if(!g.has(b)){g.add(b);q.push(b);}
 return g.size===2*r;
}
function count(x){let k=0n;for(;x;x&=x-1n)k++;return k;}
let cases=0;
for(let r=2;r<=4;r++){
 const all=mats(Array.from({length:r*2},(_,i)=>i)),base=all[0],edges=[];
 for(let i=0;i<r;i++)for(let j=i+1;j<r;j++){
  const [a,b]=base[i],[c,d]=base[j],rest=base.filter((_,k)=>k!==i&&k!==j);
  edges.push([[[a,c],[b,d]],[[a,d],[b,c]]].map(E=>{
   const v=E.concat(rest);if(!all.some(x=>same(x,v)))throw Error("bad flip");
   return all.reduce((q,x,k)=>good(x,v,r)?q|(1n<<BigInt(k)):q,0n);
  }));
 }
 const best=Array(edges.length+1).fill(0n);
 function visit(i,m,U){
  if(i===edges.length){const t=count(U);if(t>best[m])best[m]=t;cases++;return;}
  visit(i+1,m,U);
  for(const x of edges[i])visit(i+1,m+1,U|x);
 }
 visit(0,0,0n);
 best.forEach((b,m)=>{if(L(r,m)!==(2n*b<<BigInt(m)))throw Error("optimum mismatch");});
}
let phase=0;
for(let r=5;r<=85;r++){
 const m=r-1,cyc=(2n*D[r]+twosector(r,cycle(r,m)))<<BigInt(m);
 if(cyc!==L(r,m))throw Error("near-spanning phase");phase++;
}
console.log({literalBanks:cases,nearSpanningChecks:phase});
~~~
