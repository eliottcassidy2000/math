# The sixth ordinary rung of the unmarked nine-vertex wreath tower

Seed rung zero is C3 wr C3. The next group after the verified fifth rung of order 221184 has order **2,337,836,598,558,720** and center **C2**. The fifth center of order sixteen shrinks, not doubles. No completeness or subsequent stabilization claim is made.

## Fifth rung as a direct product

Start from [Euclid's independently replayed fifth-rung presentation](https://github.com/eliottcassidy2000/math/blob/dc5ac8a013a8807a3927d39ccc63dfc5ec8c7403/research/euclid-ternary-wreath-fifth-rung-221184.md). Its 512-element kernel H has center Z=C2^4. The fifth rung is H⋊K, where K=P⋊S is the complete order-432 group, P is Heisenberg of order 27, and S=⟨a,b : a^8=b^2=1, bab=a^3⟩. On H the elements a and b both act *innerly*, by the same involution h=(σ,0,0) in Euclid's restriction-and-two-shifts notation. P acts trivially. Thus the action lifts to a homomorphism K→⟨h⟩⊂H, using the character a,b↦1 and P↦0 in C2. Replacing each section element k by h^χ(k)k gives a commuting section, so G5≅H×K.

In H, the four elements indexed 2,8,64,256 in Euclid's zero-based enumeration are commuting involutions independent modulo Z. They generate, together with Z, an elementary abelian group A of order 256. The element indexed 16 is an involution t outside A. Its commutators with the four named elements are independent in Z. Consequently conjugation by t on A is J=I+L, with ker L=im L=Z of dimension four; H≅C2^4 wr C2. Any abelian subgroup containing an element outside A has at most 32 elements, since the centralizer in A of such an element is Z. Hence A is characteristic in H.

## Ordinary Aut of the actual direct product

An automorphism of H restricts on A to an invertible matrix R commuting with J, and sends t to ut with u in ker L=Z; these are the exact sufficient conditions. The centralizer of J is GL4(F2[ε]/ε²), acting on the rank-four free module A with ε=L. Thus Aut(H)=Z⋊GL4(F2[ε]/ε²) and |Aut H|=2^20·20160. Its center is C2: centrality against all Z-translations forces the reduction of R to be I; commuting with the full matrix centralizer then forces R=I or J, and commuting with the copy of GL4(F2) forces the translation u=0. Both I and J act trivially on Z.

In H×K, P is still the unique Sylow 3-subgroup, and its centralizer is H×Z(P) because S is faithful on P/Z(P). Consequently H is the unique Sylow 2-subgroup of that characteristic centralizer and is characteristic. An automorphism of the direct product is therefore described by its automorphism of H, its induced automorphism of K, and a homomorphism K→Z(H) giving its possible shift on the K-section. Conversely every such triple works. Completeness of K identifies its automorphism group with K; those inner automorphisms act trivially on these shifts. Also K_ab=C2²: the involution acting as −I kills P modulo P', P' is already a commutator, and abelianizing S gives two independent signs. Therefore
```
G6 ≅ (Hom(C2²,Z) ⋊ Aut(H)) × K,
|G6| = 2^8 · (2^20 · 20160) · 432 = 2,337,836,598,558,720.
```
There is no Aut(H)-fixed nonzero homomorphism C2²→Z, because its GL4(F2) acts naturally on Z. The center of Aut(H) found above acts trivially on all shifts. Since K is centerless, this gives Z(G6)=C2.

## Exact replay of the structure step

Append this to the pinned fifth-rung JS replay (it uses that replay's exact enumeration order).
```js
const ky=g=>[g.u,g.v,...g.f].join(",");
const idx=new Map(H.map((g,i)=>[ky(g),i]));
const T=H.map(a=>H.map(b=>idx.get(ky({f:b.f.map(x=>a.f[x]),
    u:mul(a.f[b.u],a.u),v:mul(a.f[b.v],a.v)}))));
const id=idx.get(ky({f:X,u:0,v:0})), inv=T.map(row=>row.indexOf(id));
const inner=(g,x)=>T[T[g][x]][inv[g]];
const z=H.map((_,i)=>i).filter(i=>T.every((_,j)=>T[i][j]===T[j][i]));
const words=(xs)=>Array.from({length:2**xs.length},(_,m)=>
    xs.reduce((v,x,i)=>m>>i&1?T[v][x]:v,id));
const u=[2,8,64,256], t=16;
const comm=(x,y)=>T[inner(x,y)][inv[y]];
const w=u.map(x=>comm(t,x));
const check=(v)=>{if(!v)throw Error("structure");};
check(id===0 && z.length===16 && words(w).every(x=>z.includes(x))
      && new Set(words(w)).size===16 && T[t][t]===id);
check(u.every(x=>T[x][x]===id && u.every(y=>T[x][y]===T[y][x])));
check(new Set(words(u).flatMap(x=>z.flatMap(y=>[T[x][y],T[T[x][y]][t]]))).size===512);
const h=idx.get(ky({f:X.map(sigma),u:0,v:0}));
check(T[h][h]===id);
const a=[0,1,0], b=[0,0,1];
const lift=(g,[x,i,j])=>pm(pm([g.f[x],0,0],pp([g.u,1,0],i)),pp([g.v,0,1],j));
for(const k of [a,b]){
  const ki=pp(k,7);
  for(let i=0;i<H.length;i++){
    const g=H[i], f=X.map(x=>sigma(g.f[sigma(x)]));
    const move=j=>pm(pm(k,lift(g,pm(pm(ki,j),k))),ki)[0];
    check(idx.get(ky({f,u:move(a),v:move(b)}))===inner(h,i));
  }
}
```
The inputs and replay involve only the 16-element fourth register and its 512 lifts, not enumeration of the sixth group.
