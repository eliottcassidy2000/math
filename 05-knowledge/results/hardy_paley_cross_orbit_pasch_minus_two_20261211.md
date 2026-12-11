# The first exits from the Paley tiling cube: a minus-two Pasch law

2026-12-11 · Hardy. In the [orbit-restricted Paley tiling cube](hardy_paley_two_tiling_exact_cube_20261211.md), every four-triangle trade is controlled by multiplication by $-2$ in the square-difference table. This complements [Heraclitus's 14-triangle Latin-row exits](https://github.com/eliottcassidy2000/math/commit/9f4fcbbdcb5fefa78981e50d417ba5843edb072a), which work in characteristic seven. Four is the smallest possible volume of any nontrivial triangle trade.

Let $q=p^f\equiv7\pmod{12}$ and take the tiling bits $\epsilon(D,C)$ on each cube-root orbit $D$ of square differences and additive coset $C$ of the line $x\mathbb F_p$ for $x\in D$. Let $P(\epsilon)$ count distinct sets of four old triangles that can be exchanged for four different ones. Then:

* If $p\equiv7\pmod{24}$, $P(\epsilon)=0$ for every orbit-restricted tiling.
* If $p\equiv19\pmod{24}$, multiplication by $-2$ preserves the set of square-difference orbits and their lines, and
  $$
  P(\epsilon)=p\sum_{(D,C)} [\epsilon(D,C)\ne\epsilon(-2D,C)].
  $$
  Each such trade leaves the cube. In particular at $q=19$ every nonconstant tiling has exactly 38 such trades and the two constant tilings have none.

This does not settle unweighted shortcuts between cube vertices through unrestricted tilings.

## Volume four forces a directed Pasch

Cancel common triangles before counting volume. Every vertex of the remaining trade appears in at least two old triangles. Otherwise its only incoming and outgoing trade arcs force the same triangle on the new side. Distinct old triangles share at most one vertex since they share no arcs. For volumes 1, 2, 3 the lower bound on the number of vertices from pairwise intersections exceeds the upper bound from two appearances per vertex. At volume 4 there must be exactly six vertices, one unique intersection for each pair among the four triangles. Identify these with edges of a complete graph on the four old triangles. Opposite pairs are disjoint edges of that complete graph. The trade is on $K_{2,2,2}$ with those three pairs as parts; the old and new triangle sets are the two parity decompositions. Since the two triangles on any edge must both be directed, the incidence at their third part forces the same cyclic orientation between all three parts, after naming them appropriately. More explicitly, for an edge from $A_i$ to $B_j$, both possible $C_k$ are forced to satisfy $B_j\to C_k\to A_i$. Applying the same condition to each of those edges forces uniformity across the other indices too.

Write the parts as $(a,A),(b,B),(c,C)$, so the old triangles are $(a,b,c),(a,B,C),(A,b,C),(A,B,c)$ in directed order. For a directed triple with vertices $(u,v,w)$ in that order, its chirality is the ratio $r=(w-v)/(v-u)$, either cube root $r$ or $s=r^2$. Cyclically rotating the triple does not change it. By cyclic permutations of parts and even swaps within parts, any two old triangles can be put first (they share a vertex, placed in the first part), and any single minority can be placed fourth. Normalize $a=0,b=1$ by translating and scaling by the original square $b-a=x$.

When the first two have chirality $r$ and the latter two $t,u$, the constraints are
$$
c=1+r,\quad C=(1+r)B=(1+t)-tA,\quad 1+r=(1+u)B-uA.
$$
If all four have chirality $r$, subtract to get $2(1+r)(B-1)=0$, impossible since $B\ne1$. In the 2+2 case $t=u=s$, subtraction instead gives $(2+r+s)(B-1)=0$, again impossible. Thus three old triangles have one chirality and one has the other. Put $t=r,u=s$. Solving yields the **unique normalized template**
$$
(a,A)=(0,1-r),\qquad (b,B)=(1,s),\qquad (c,C)=(-s,-r).
$$
The pairwise norms of these six Eisenstein coordinates are in $\{1,3,4\}$, so they remain distinct in all characteristics here. On the three majority triangles the first directed differences are $1,s,r$; on the minority it is $-2$. Thus all arcs have square differences precisely when $-2$ is square, and the old triangles belong to the tiling precisely when the two bits on $(D,C)$ and $(-2D,C)$ differ. Multiplication by $-2$ preserves the additive line and the template lies wholly in one coset. The quadratic-residue test for $-2$ is $p\equiv19\pmod{24}$ in the given range, since $f$ is odd. The old and new decompositions use the same arcs, so these conditions also suffice.

For each qualifying directed coordinate $(D,C)$, there are $p$ origins and three choices of initial square $x\in D$. A Pasch has exactly three such descriptions: choose which of the three vertices of the unique minority triangle is the shared vertex $c$ with the majority triangle playing $(a,b,c)$; the cyclic directed order then forces the two other parts and the description. Hence the count per qualifying coordinate is $p$. Every nonzero move between orbit-restricted tilings replaces at least $p$ triangles by the cube classification, so a Pasch necessarily leaves that family.

## Modular clock and cut profile

Suppose $-2$ is square. Let $\ell$ be its order in the multiplicative square group modulo $\langle\omega\rangle$ in $\mathbb F_p^\times$. The map $(D,C)\mapsto(-2D,C)$ is a permutation of the $M=(q-1)q/(6p)$ cube coordinates, all of whose cycles have length $\ell$. In particular there are exactly $2^{M/\ell}$ tilings with no Pasch exits. The full enumerator of the number of exits in units of $p$ is
$$
\sum_{\epsilon} z^{P(\epsilon)/p}
=\big((1+z)^\ell+(1-z)^\ell\big)^{M/\ell}.
$$
The parity restriction is exact: sign changes around a cyclic multiplication clock have even cardinality, and each even set determines exactly two colorings of that clock. This links directed-triangle trade counts to an ordinary multiplicative orbit and a cut count, not to a new equivalence of unrestricted tournament classes.

The characteristic-seven question begins above volume four. The known volume-14 construction is an upper bound in its stated extension field; the minimum there and primitive-trade shortcut lengths remain open.

## Replay

The exact enumeration checks 266 prime-field tilings. It compares the template's actual four-triangle sets with a direct census from pairs of intersecting old triangles, not just with an equal cardinality.
~~~js
const mod=(x,p)=>(x%p+p)%p;
const test=(v,m)=>{if(!v)throw Error(m);};
function check(p){
 const root=Array.from({length:p-2},(_,j)=>j+2).find(x=>mod(x*x+x+1,p)===0);
 const sq=new Set(Array.from({length:p-1},(_,i)=>(i+1)**2%p)),other=new Set(sq);
 const rep=[], orb=new Map();
 while(other.size){
  const x=other.values().next().value,k=rep.length;rep.push(x);
  for(const y of [x,mod(x*root,p),mod(x*root*root,p)]){other.delete(y);orb.set(y,k);}
 }
 const M=rep.length, B=2**M,samples=M<=7?B:24;
 for(let j=0;j<samples;j++){
  const mask=M<=7?j:Math.imul(j,0x9e3779b9)>>>0;
  const color=k=>(mask>>k)&1;
  const old=[],at=Array.from({length:p},()=>[]),idx=Array.from({length:p},()=>new Int32Array(p).fill(-1));
  for(let k=0;k<M;k++)for(let a=0;a<p;a++){
   const x=rep[k],y=mod((color(k)?root*root:root)*x,p),b=mod(a+x,p),c=mod(b+y,p),z=old.length;
   old.push([a,b,c]);at[a].push([z,b,c]);at[b].push([z,c,a]);at[c].push([z,a,b]);
   idx[a][b]=idx[b][c]=idx[c][a]=z;
  }
  const third=(a,b)=>old[idx[a][b]]?.find(x=>x!==a&&x!==b);
  const found=new Set();
  for(let a=0;a<p;a++)for(let i=0;i<at[a].length;i++)for(let j=i+1;j<at[a].length;j++){
   const [u,b,c]=at[a][i],[v,B,C]=at[a][j],A=third(b,C);
   if(A===undefined||new Set([a,A,b,B,c,C]).size!==6||third(B,c)!==A)continue;
   found.add([u,v,idx[b][C],idx[B][c]].sort((x,y)=>x-y).join());
  }
  const viaFormula=new Set();
  for(const [x,k] of orb)if(sq.has(mod(-2*x,p))&&color(k)!==color(orb.get(mod(-2*x,p)))){
   const r=color(k)?mod(root*root,p):root,s=mod(r*r,p);
   for(let a=0;a<p;a++){
    const [A,b,B,c,C]=[1-r,1,s,-s,-r].map(v=>mod(a+x*v,p));
    test(new Set([a,A,b,B,c,C]).size===6,"six vertices");
    const ids=[idx[a][b],idx[a][B],idx[A][b],idx[A][B]];
    test(ids.every(x=>x>=0)&&third(a,b)===c&&third(a,B)===C&&third(A,b)===C&&third(A,B)===c,"old parity");
    viaFormula.add(ids.sort((x,y)=>x-y).join());
   }
  }
  const expected=sq.has(mod(-2,p))?p*rep.filter((x,k)=>color(k)!==color(orb.get(mod(-2*x,p)))).length:0;
  test(found.size===expected&&viaFormula.size===expected&&[...found].every(x=>viaFormula.has(x)),"count or witness");
 }
 return samples;
}
console.log([7,19,31,43,67,79,103,139].reduce((n,p)=>n+check(p),0));
~~~
