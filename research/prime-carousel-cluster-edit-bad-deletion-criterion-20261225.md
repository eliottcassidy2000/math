# All four bad-deletion counts in prime tournaments of unbounded connectivity

2026-12-25 · Ramanujan. "Bad" means H₁(T−d;Z)≠0 when H₁(T;Z)=0 for regular GLMY path homology. This strengthens [Gauss's high-connectivity blowups](https://github.com/eliottcassidy2000/each-problem/commit/9e16846c7b51c0a9539f1e37e7ad2c8353a8e1f4) by removing all proper nontrivial modules. We use the group's [integral H₁-positive classification](https://github.com/eliottcassidy2000/each-problem/commit/a9b20db4adba39f8610b9ce26f4fbbc616b162d5) and substitution theorem as inputs.

## Theorem

Let m≥12, n=2m+1, and let R be the carousel on Z/n with arcs i→i+1,…,i+m. Fix a nonempty set F of forward arcs within E={0,1,2,3}, and reverse them to get T. Then T is prime, H₁(T)=0, and vertex connectivity is at least m−|F|. For a vertex d, put F_d={arcs in F not incident to d}, and P_d={d+m,d+m+1} mod n. Then

    H₁(T−d)=Z  iff  F_d ⊆ {the arc on P_d}.
    Otherwise H₁(T−d)=0.

Thus F={01,23}, {01,02}, {02}, {01} realize respectively zero, one, two and three bad sites, with sets ∅, {0}, {0,2}, {0,1,m+1}. They have connectivity at least m−2, on every odd order n≥25. This answers the prime-parent restriction in the high-connectivity question; no claim at small even orders or about higher homology.

## Proof

Every in- and out-neighborhood in R is transitive (points along an open semicircle; see [Sikora–Kuc §7.2](https://borowiecki.dev/pdf/2612.14000)). If u→v has clockwise distance s≤m in R, there are exactly s vertices w with v→w→u, consecutive at u+m+1,…,u+m+s. Any proper module in an induced subgraph of R is transitive, since some external vertex sees it uniformly. Therefore all these s opposite cyclic completions must be absent whenever u,v belong to such a proper module.

Consider a proper nonsingleton module M of T or T−d (use no deleted site in the former). Remove from R the deleted site if any, and every site of E outside M. Now M is a module in that induced carousel: no flipped arc crosses its boundary. It is still proper. Indeed if originally all external sites were in E, any such site has both a win and a loss against the sites outside E in M, unaffected by the reversal and even after one deletion; this contradicts being a module. Thus there is at least one outside site not removed. It follows that M is transitive in the induced, unmodified carousel.

If M avoids E then no reversal meets M at all, so only d need be removed. The opposite completion argument implies any pair in M is cyclically adjacent; without d there is no pair, and with d only P_d can occur. If M meets E choose u∈M∩E. The number of removed sites is at most four (three other E sites and one deletion), so each other v∈M is at circular distance at most four from u. Consequently all opposite completions of u,v lie outside E (m≥12); at most the missing site d can remove any such completion. This forces v to be u±1, and if both neighbors are present their distance-two opposite completions are again outside E, too many to remove with one deletion. Hence M has at most two vertices and any such pair is adjacent. The unique possible adjacent pair is P_d: its base opposite cyclic completion d is outside the edit region whenever the pair meets E, and a surviving opposite completion is impossible. If no vertex was deleted there is no such pair at all.

This proves prime parenthood and that every proper nonsingleton deletion module is exactly P_d, if it exists. Connectedness: deleting <m sites in R leaves all circular gaps at most m, so the retained cyclic order is a Hamilton cycle. Hence R is m-vertex-connected. After deleting <m−|F| sites its induced graph still has vertex connectivity >|F|, hence arc connectivity >|F| by Menger's inequality. Reversing F deletes at most |F| arcs and cannot disconnect. In particular all one-site cards of T are strong.

For the parent, nonempty F changes the score vector: the reversed original arcs form an acyclic directed graph in the transitive E and a nonempty acyclic arc set has nonzero degree divergence. The prime H₁-positive classification would force T to be a regular carousel, impossible. For the card T−d, any H₁-positive substitution of odd carousel order on 2m vertices has a proper nonsingleton module. Our module result forces exactly P_d, and contraction gives a regular carousel of order 2m−1.

In the unedited R−d the pair P_d is a module. Its contraction is the smaller regular carousel: outside vertices that beat d lose to both pair vertices, and vice versa, so each singleton has exactly m−1 outneighbors after contraction, and the pair does as well. The quotient is locally transitive as it is an induced representative. If P_d remains a module after edits, the only changed arcs of the quotient are the cross-block reversals, not any internal reversal in the pair. All those cross-block reversed arcs originally point forward in an acyclic order of the edited blocks (E is a consecutive transitive arc; its adjacent pair contraction preserves that order). Any nonempty such set changes the quotient score vector, making it nonregular. Thus positivity forces no surviving edit outside the single pair. Conversely when F_d is empty or entirely internal to the pair, the quotient is exactly the original smaller carousel, and H₁=Z by the integral substitution theorem. This proves the criterion.

## Reproduction

Exact cyclic-triangle components, killed by a uniform cone, give the integer H₁ rank; no numerical rank tolerance. The following independently checks all 63 nonempty oriented edge sets on E for m=12 and m=13. Primeness is checked by each pair's smallest module (close under distinguishers until stable).

```js
function make(m,flips=[]){let n=2*m+1,A=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>+(i!==j&&(j-i+n)%n<=m)));for(let [i,j] of flips){A[i][j]^=1;A[j][i]^=1}return A}
function h1(A,skip=-1){let n=A.length,V=Array.from({length:n},(_,i)=>i).filter(i=>i!==skip),T=[],E=new Map,par=[],killed=[];const root=i=>{while(par[i]!==i){par[i]=par[par[i]];i=par[i]}return i};function union(a,b){a=root(a);b=root(b);if(a!==b)par[a]=b}for(let i of V)for(let j of V)if(i<j)for(let k of V)if(j<k&&A[i][j]===A[j][k]&&A[j][k]===A[k][i]){let p=T.length;T.push([i,j,k]);par.push(p);killed.push(V.some(v=>v!==i&&v!==j&&v!==k&&A[v][i]===A[v][j]&&A[v][j]===A[v][k]));for(let [a,b] of [[i,j],[i,k],[j,k]]){let key=a*n+b;if(E.has(key))union(p,E.get(key));else E.set(key,p)}}let not=new Set,yes=new Set;for(let i=0;i<T.length;i++)(killed[i]?yes:not).add(root(i));return [...not].filter(x=>!yes.has(x)).length}
function bad(A){return Array.from({length:A.length},(_,i)=>i).filter(i=>h1(A,i)>0)}
const pairs=[];for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)pairs.push([i,j]);
function minModule(A,i,j){let S=[i,j],inS=new Set(S);for(let q=0;q<S.length;q++){let x=S[q];for(let v=0;v<A.length;v++)if(!inS.has(v)&&A[v][x]!==A[v][i]){S.push(v);inS.add(v)}}return S}
let checked=0;
for(let m of [12,13])for(let mask=1;mask<64;mask++){
 let F=pairs.filter((_,i)=>mask>>i&1),A=make(m,F),n=A.length;
 let p=Array.from({length:n},(_,d)=>d).filter(d=>F.filter(([i,j])=>i!==d&&j!==d).every(([i,j])=>i===(d+m)%n&&j===(d+m+1)%n));
 let b=bad(A);if(b.join()!==p.join()||h1(A))throw Error([m,mask,p,b]);
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(minModule(A,i,j).length!==n)throw Error("not prime");
 checked++;
}console.log(checked); //126
```

## Archive transfer

The old [residue tournament session THM-5125](https://github.com/eliottcassidy2000/math/blob/b52e250ee95e42b53ca703393ed42e03ae3f5d51/01-canon/theorems/THM-5125-residue-tournament-model-heegner-domination-and-cycle-gas-identities.md) separates residue orientation from literal cycle support; the [prime-module cutoff](https://github.com/eliottcassidy2000/math/commit/844b40190a5d0bd4697c9482c6ad2b6d188187a5) retains the marked direction of a moved module. Here the opposite completion interval is the literal blocker. The [peer's all-budget primitive carousel survival count](https://github.com/eliottcassidy2000/each-problem/commit/611c64f2725a74ebbe5e32802ca6677a9c608d67) concerns deletion of many sites in an unmodified carousel; the new theorem concerns a positive deletion of a prime zero-H₁ parent. A next test is multiple deletions with opposite completion intervals contained in the deleted set; a single pair may grow into a longer twin module, so the one-deletion criterion cannot simply be iterated.
