# The Paley elliptic apex link tolerates fewer edits than its minimum degree

Start from the [unsigned-face apex and trace reconstruction](https://github.com/eliottcassidy2000/math/blob/c0a0edb4aa20e679ccfa898b3d91e7e1b319e143/research/elliptic-paley-unsigned-cyclic-face-apex-trace-reconstruction.md), and distinguish total face separation from the [marked chart distance](https://github.com/eliottcassidy2000/math/blob/19cf6574f87ccf8b6b0dffcf2c5eb47ce7462663/research/euler-paley-apex-unsigned-face-distance.md). Let p≡3 mod 4 be prime, p≥7, and f a monic cubic without roots in F_p. Write a=−Σχ(f(x)) for the elliptic trace. Attach apex A with out-neighbor shore X={χ(f(x))=+1} and other shore Y. Retain just unordered cyclic triples.

Let G be the link of A: its edges xy stand for cyclic triples Axy. In the original tournament G is exactly the bipartite graph of arrows from X to Y. Set δ=min degree of G.

**Theorem.** For every such prime and cubic the edge connectivity of G equals δ, taking the connectivity of a disconnected graph to be zero. In particular G is connected for all p≥11; at p=7 there are exceptions. If fewer than δ faces of the full hypergraph are inserted or deleted, the edited hypergraph still determines the apex and the true unordered shore partition. Consequently it determines the exact unsigned trace, and **one authenticated original apex arrow** determines its sign. This is actual trace recovery after corruption, not just robust identification of the apex. The decoder does not claim a polynomial-time algorithm for arbitrary damaged input.

## Large primes: the link has no cut smaller than δ

A vertex's link degree is (p+s(v)a−C_v)/4, with s(v)=χ(f(v)) and C_v=Σ_x χ((x−v)f(x)). The cubic and monic squarefree quartic Hasse bounds give δ≥(p−4√p+1)/4. Thus δ>√p+3 for p≥85.

Suppose some cut, between two nonempty vertex sets, has at most δ−1 link edges. On each side, let u,v be the numbers of X and Y vertices. Both are positive, since a side containing vertices of just one shore contributes at least δ outgoing cut edges in the undirected link. In fact min(u,v)≥δ−1. If the smaller size is k between 2 and δ−2, the opposite shore on that side loses at least k(δ−k)≥δ edges across the cut. If the smaller size is 1, the other size must be 1 (otherwise at least 2(δ−1) edges cross), and two vertices alone again contribute at least 2(δ−1) cut edges.

Choose δ−1 vertices of X from one side and δ−1 of Y from the other side. Of the (δ−1)² base arcs between them at most δ−1 are oriented X→Y; those alone give link edges. Their total signed character imbalance has magnitude at least (δ−1)²−2(δ−1). But the Paley sign matrix satisfies QQᵀ=pI−J by quadratic character orthogonality, so its operator norm bounds the same imbalance by √p(δ−1). This forces δ−3≤√p, contradiction. Since deleting all edges at a minimum-degree vertex disconnects G, the asserted equality follows.

For p≤83 the replay checks every rootless depressed cubic up to scaling. Translation to remove the quadratic term is valid for p>3. Under x↦cx with c nonzero, rescaling the monic cubic gives coefficient orbit (a_1 c²,b_1 c³) for f=x³+a_1 x+b_1. A square c preserves base and apex arrows; a nonsquare reverses both, so in either case cyclic triples and the link are unchanged up to relabeling. The replay computes global minimum cuts by maximum-adjacency contraction. At p=7 exactly two scaling orbits have disconnected links (e.g. x³+3), and all other checked links are connected.

## Recovering the exact trace after face edits

In the clean face hypergraph, the degree difference between a base vertex v and A is d_G(v)+(a²−1)/8. Here a is odd, since the cubic has no roots and p is odd. So the unique low-degree vertex is separated by at least δ when δ>0. Each face edit changes any such difference by at most one; fewer than δ edits cannot move the decoded apex.

On the edited link, choose the unordered bipartition maximizing the number of crossing edges. For any alternative partition other than the planted one and its swap, the set of vertices that change side is a nontrivial cut. At least δ genuine link edges cross that change set and would become monochromatic. If D link edges were deleted and I inserted, the alternative leaves at least δ−D monochromatic edges, while the planted partition leaves at most I. Since D+I<δ, the planted partition is uniquely optimal up to swap. Its size difference yields |a|, and one original traced apex arrow names the shores and yields a. The edit radius is sharp for the link bipartition rule without other arithmetic promises: deleting exactly δ edges at a minimum-degree vertex leaves that vertex free to change shores. We do not claim sharpness for all decoders using the full hypergraph and the monic-cubic promise.

Thus keeping just the link (once the apex is named) is enough to read the trace, without reconstructing the Paley base. In [odd-cycle trace-table erasure](https://github.com/eliottcassidy2000/math/blob/a196f94b405882f82ff5aecc3a862e33f25376f7/research/weil-paley-elliptic-three-erased-trace-rows-and-odd-unicycles.md), a different retained mark, a weighted incidence equation, controls recoverability. The [marked torus seam](https://github.com/eliottcassidy2000/abstract-structures/blob/f82e320c8df7e8a56dfc110c30adffa5aa152414/abstract-concepts/brier240-shared-exponents-and-tournament-slope-topology.md) likewise separates reconstructing a partition from orienting it. No global elliptic conjecture follows.

## Finite replay

```js
const result=(()=>{
function mincut(E){
 const p=E.length, A=E.map(L=>{const row=new Int16Array(p);for(const y of L)row[y]=1;return row;});const nodes=Array.from({length:p},(_,i)=>i);let best=p;
 while(nodes.length>1){
  const w=new Int16Array(p),used=new Uint8Array(p);let prev=-1,c=-1;
  for(let j=0;j<nodes.length;j++){
   c=-1;for(const v of nodes)if(!used[v]&&(c<0||w[v]>w[c]))c=v;
   if(j===nodes.length-1){best=Math.min(best,w[c]);for(const v of nodes)if(v!==prev&&v!==c)A[prev][v]=A[v][prev]=A[prev][v]+A[c][v];nodes.splice(nodes.indexOf(c),1);break;}
   used[c]=1;prev=c;for(const v of nodes)if(!used[v])w[v]+=A[c][v];
  }
 }return best;
}
const R=[];
for(let p=7;p<=83;p+=4){let prime=true;for(let q=2;q*q<=p;q++)if(p%q===0)prime=false;if(!prime)continue;
const Q=new Int8Array(p).fill(-1);Q[0]=0;for(let v=1;v<p;v++)Q[v*v%p]=1;
const seen=new Uint8Array(p*p);let n=0,dis=0,bad=[],dmin=p,dmax=0,eMin=0;
for(let a=0;a<p;a++)for(let b=0;b<p;b++){if(seen[a*p+b])continue;
 const sign=Array.from({length:p},(_,x)=>Q[(x*x*x+a*x+b)%p]);if(sign.includes(0))continue;
 for(let c=1;c<p;c++){const a1=a*c*c%p,b1=b*c*c*c%p;seen[a1*p+b1]=1;}
 n++;const E=sign.map((s,x)=>sign.map((t,y)=>t===-s&&Q[(y-x+p)%p]===s?y:-1).filter(y=>y>=0));
 const d=Math.min(...E.map(x=>x.length)),k=mincut(E);dmin=Math.min(dmin,d);dmax=Math.max(dmax,d);dis+=Number(k===0);
 if(k!==d)bad.push([a,b,k,d]);
 }
 R.push({p,n,dis,dmin,dmax,bad});
}return R;
})();
if(result.map(x=>x.n).join()!=="4,4,8,8,12,16,16,20,24,24,28,28"||
 result.some(x=>x.bad.length || x.dis!==(x.p===7?2:0)))throw Error(JSON.stringify(result));
```
