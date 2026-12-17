# The unbased ordered square recovers a cyclic order, not a linear order

The [marked carousel square](https://github.com/eliottcassidy2000/abstract-structures/blob/558571391754e5ed4abe7d6a57f2717045a37891/research/carousel-pentagon-arbitrary-named-ordered-square.md) distinguishes r! words in its named coefficient frame at the second binary digit. If the return is known only up to **inner conjugacy** in that same register, exactly (r−1)! classes survive, each a cyclic rotation class. The coefficient axes remain named; this is not quotienting by arbitrary automorphisms of the register.

Let the register be the two-step group with (x,z)(y,w)=(x+y,z+w+(x_i y_j)_(i<j)). For a square of a word using every named generator once, x_i=2 and z_ij=1+2b_ij where b_ij is one when i precedes j. Conjugation by a register element with first coordinates a_i leaves x intact and adds
```
a_i x_j − x_i a_j = 2(a_i−a_j)
```
to each central slot (the opposite convention changes only the common sign).

For i<j<k, the central sum z_ij+z_jk−z_ik is therefore invariant. For an order it is exactly 1 or 3 according to the induced oriented cyclic order of those three labels. These values are distinct modulo any m≥3, and at m=2 they coincide. For any chosen anchor, the triples through it compare every pair in the linear ordering starting just after that anchor. Thus their invariant values recover the whole cyclic order. Conversely rotating a product P Q to Q P conjugates it by P, hence also conjugates their squares, already over the integral register. This proves the claimed equivalence at every modulus m≥3, or integrally. No commutator coordinates of the conjugating element need to be known.

For seven labels the 5,040 based square readings descend to 720 conjugacy classes of exactly seven words. The [cyclic-marker archive](https://github.com/eliottcassidy2000/math/blob/2985556ed09a1459cb9804fc0a87ab7f22de895b/01-canon/theorems/THM-2439-cyclic-marker-replica-degree-and-homometric-gram-boundary.md) similarly distinguishes a basepoint from the cyclic object, but its Fourier Gram is not the ordered central invariant here. In the [Mac Lane/Neményi comparison](https://github.com/eliottcassidy2000/math/blob/438bdd3815b39b8e291d43bc55f5a4da7af67fe4/research/nemenyi-isothermal-braid-pentagon-marked-tournament-tensor.md), rebracketing preserves even the linear order; forgetting the basepoint preserves the cyclic order only in this specified ambient register. Trace, scalar pressure, or arbitrary basis changes can be coarser.

```js
const perms=a=>a.length?a.flatMap((x,i)=>perms(a.filter((_,j)=>i!==j)).map(y=>[x,...y])):[[]];
const s=new Map();
for (const w of perms([0,1,2,3,4,5,6])) {
  const rank=[];w.forEach((x,i)=>rank[x]=i);
  const z=(i,j)=>rank[i]<rank[j]?3:1;
  let key="";
  for(let i=1;i<7;i++)for(let j=i+1;j<7;j++)key+=(z(0,i)+z(i,j)-z(0,j)+4)%4;
  s.set(key,1+(s.get(key)||0));
}
if(s.size!==720||[...s.values()].some(v=>v!==7))throw Error("classes");
```
