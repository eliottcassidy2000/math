# An unmarked 49-vertex elliptic tournament remembers both axes, but not their naming

[Feng's survey](https://arxiv.org/pdf/2612.21913v1), Sections 1–3, separates a tensor's shared-label resource from the additional structure placed on its labels. The [reachable-transcripts atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/reachable-transcripts-versus-linear-cut-rank.md) makes a parallel distinction for small tournaments. Extend the [archive's single elliptic eigenspace example](https://github.com/eliottcassidy2000/math/blob/be150368e0d4028795da5f91d75ca4baca9221b8/research/hardy-mondrian-torus-petersen-riesel-marked-covers.md) to the entire two-dimensional module. This gives a finite example with a certified ordinary terminal rung, and separates the intrinsic arithmetic register from the direction mark.

## Exact graph and tower

Take the complex elliptic curve C/Z[ω], where ω is a primitive cube root of unity. Its 7-torsion is an abstract F7-vector space V of dimension two; multiplication by ω has the two distinct eigenvalues 2 and 4. Choose eigenbasis coordinates and let D=diag(2,4). Each nonzero vector belongs to a D-orbit of size three, disjoint from its negative orbit. Choose one orbit from each negative pair to make an allowed-step set S, and orient x→y iff y−x belongs to S. All 256 choices give tournaments invariant under the translations and D.

Encode (x,y) by x+7y. Use the representative orbits of 1,7,8,9,10,11,12,13, selecting their displayed side except negate the orbit of 8. This is mask 4 in the replay. The graph's full group is **G₀=V⋊⟨D⟩**, order 147, without naming any origin or axes. Indeed 49 translations act transitively, and the exact rooted color refinement and arc check leaves just three stabilizers. The same computation certifies this full group for 240 named choices out of 256; the other sixteen are not classified here. With the origin unmarked, V is still characteristic: in fact the derived group is V, since D−1 is invertible. Conjugation of G₀/V on V intrinsically recovers the unordered pair of eigenlines. A name for the generator of the cyclic order-three quotient orders the eigenlines by 2 and 4; the abstract quotient alone does not name the generator.

For a faithful coprime semidirect product V⋊H in this example, V is its unique Sylow 7-subgroup. An automorphism restricts to a linear map normalizing H on V. Conversely all such maps act, and the only remaining automorphisms are changes by translation: every complement cocycle is principal by averaging over H (its order is invertible in F7). Thus
```
Aut(G₀) = V ⋊ N,
N = (F7^× × F7^×) ⋊ C2,  the diagonal scalings and coordinate swap.
```
The order is 49·72=3528. The normalizer N is self-normalizing in GL2(7): its characteristic derived subgroup is {diag(a,a^(-1)):a∈F7^×}, whose two eigenlines pin any ambient normalizer to the monomial matrices. Applying the same coprime argument now shows G₁=Aut(G₀) is complete. Its center is trivial (a central element must act trivially on V and then be a vector fixed by N). The seed is centerless and not complete, so the **first complete rung is 1**, counting G₀ as rung 0; the group orders are 147→3528→3528. This neither encodes a halting computation nor recovers the curve's geometric automorphism group at the second rung.

The ordered eigenline names do not survive the full group automorphism step: the swap in N conjugates D to D^(-1). Another added symmetry, −I, preserves vector addition but reverses all tournament arcs. Hence the ordinary step preserves the arithmetic register and the unordered pair of axes, not an arbitrary directed table on them.

## A concrete wire-cut comparison

Over C let the directed triangle tensor record 1[a+b+c=0] for a,b,c in S, and let the unmarked version allow all of V. The directed tensor has 300 ordered nonzero entries on 24 labels per leg. Each label occurs (the per-label counts range from 8 to 15), and the nonzero row supports of any leg flattening are disjoint, since b+c specifies a. Its three flattening ranks are all 24. For a pairwise-wire restriction in Feng's linear model this yields the lower bound (3/2)log₂24 per tensor copy, by multiplying the three cut constraints; it does **not** prove that the directed tensor attains the bound. The unmarked full addition tensor has flattening ranks 49 and becomes the shared-label diagonal tensor after finite Fourier transforms, so its asymptotic wire cost is (3/2)log₂49 in that model. This is abstract seven-torsion symmetry and finite linear algebra. It is not elliptic-curve rank, a Tate exchange bound, or a claim that the cutoff cost determines the automorphism group.

## Replay

Rooted refinement iterates out-neighbor counts into every existing color class. An automorphism fixing zero preserves these classes. The exact backtracker assigns a candidate only when it also respects all previously assigned arcs.
```js
console.log((()=>{
const mod=x=>(x%7+7)%7,vec=i=>[i%7,(i/7)|0],idx=(x,y)=>mod(x)+7*mod(y);
const D=i=>{let [x,y]=vec(i);return idx(2*x,4*y)},neg=i=>{let [x,y]=vec(i);return idx(-x,-y)};
const orbs=[],seen=new Set([0]);
for(let v=1;v<49;v++)if(!seen.has(v)){let O=[v,D(v),D(D(v))];orbs.push(O);for(const x of O){seen.add(x);seen.add(neg(x));}}
const sub=(u,v)=>{const [x,y]=vec(u),[z,w]=vec(v);return idx(x-z,y-w)};
function data(mask){
 const S=new Set(orbs.flatMap((O,i)=>mask>>i&1?O.map(neg):O));
 const E=Array.from({length:49},(_,i)=>Array.from({length:49},(_,j)=>S.has(sub(j,i))));
 let c=Array.from({length:49},(_,i)=>i===0?1:0),hist=[];
 for(;;){const k=1+Math.max(...c),G=new Map(),d=c.map((x,i)=>{const n=Array(k).fill(0);for(let j=0;j<49;j++)if(E[i][j])n[c[j]]++;const a=[x,...n].join();if(!G.has(a))G.set(a,G.size);return G.get(a);});
  hist.push(G.size);if(k===G.size){c=d;break;}c=d;
 }
 return [E,c,hist,[...S]];
}
function stab(E,c){
 const X=Array(49).fill(-1),used=Array(49).fill(false);X[0]=0;used[0]=true;let n=0, visited=0, autos=[];
 function go(l){visited++;if(l===49){n++;if(n<10)autos.push(X.slice());return;}
 let best=[],a=-1;
 for(let i=1;i<49;i++)if(X[i]<0){let S=[];
 for(let j=1;j<49;j++)if(!used[j]&&c[i]===c[j]&&X.every((y,x)=>y<0||E[i][x]===E[j][y]))S.push(j);
 if(S.length===0)return;
 if(a<0||S.length<best.length){a=i;best=S;if(best.length===1)break;}
 }
 for(const v of best){X[a]=v;used[v]=true;go(l+1);X[a]=-1;used[v]=false;}
 }go(1);return [n,visited,autos];
}

const out={};let max=0, visits=0;
for(let m=0;m<256;m++){
 const [E,c,H]=data(m);if(H.at(-1)!==17)continue;
 const [n,v]=stab(E,c);
 out[n]=(out[n]??0)+1;max=Math.max(max,v);visits+=v;
}
return [out,max,visits];
})());
```
