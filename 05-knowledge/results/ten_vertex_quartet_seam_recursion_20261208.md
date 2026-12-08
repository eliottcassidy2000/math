# The ten-vertex backward seam is a recursive quartet socket

The [old extreme-edge trick](arithmetic_seams_20260921_synthesis.md) flips only the extreme arc of an otherwise transitive tournament; at order ten its 257 Hamiltonian paths are the old path plus 256 two-run choices. The [quartet census](procgen_tourn_20260924_four_vertex_sheets_redei.md) gives counts 1,3,3,5 on the four classes. This note gives a common exact state space rather than treating those two recipes as separate.

## 1. Carry ordered path covers, not just Hamiltonian totals

For a tournament T write F_T(q) for the number of ways to put its vertices in q named bins, each bin an ordered directed spanning path on its own subset, with empty bins allowed. F_T(1)=H(T); F_T(0)=0 for nonempty T and 1 for the empty tournament. These values define a polynomial, since a cover with k nonempty bins contributes a constant times binom(q,k). This is a path-cover specialization of the territory of [Grinberg and Stanley's Rédei–Berge invariant](https://arxiv.org/abs/2307.05569); the transfer proof below is direct.

Write A→B for the ordered join (all A-to-B arcs forward). Let W(T) add two outer vertices a,b, with a→T→b and the sole reverse seam b→a. Then
    F_(A→B)(q) = F_A(q) F_B(q),
    F_W(T)(q) = q [ F_T(q+1) + q F_T(q) − F_T(q−1) ].

**Proof.** In an ordered join each color's path is its A-run followed by its B-run. For W and a single path, if the middle set S is nonempty, the two outer vertices appear in three positions around a one-run S, or they allow an ordered split in the form S_1,b,a,S_2. Thus H(W(S))=H(S)+F_S(2) for nonempty S; for empty S subtract one (there is only b,a). For q bins, if a,b are in different bins there are q(q−1) choices and F_T(q) internal histories. If they are in the same marked bin, its one-run term is F_T(q); the two-bin replacement term is F_T(q+1); the correction for an empty interior in that marked bin is F_T(q−1). Sum over the q choices. This proves the formula for all integer q≥1, hence as a polynomial. In particular the displayed operator is the literal version of the older proposed F(q)→q(F(q+1)+qF(q)−F(q−1)).

It follows that any tree of ordinal joins and extreme backward seams can use arbitrary tournaments as leaves. At nested depth d, evaluation at q=1 can be done with leaf information only through q=d+1, using the known empty/nonempty flags at q=0. No one-visit assumption is made: higher coordinates track exactly what can split when more ancestral seams are present.

## 2. Two actual quartet tiles in the ten-site socket

Put two four-site tiles between a,b. On each tile begin with transitive 0,1,2,3 and independently reverse (0,2) or (1,3), disjoint arcs. Write t=0,1,2 for the number turned on. A one-bit tile is one of the two converse diamonds; both bits give the strong class. For all four states the cover polynomial is
    F_Q(q)=q^4+2t q².
For the diamonds this is a source/sink joined to W(singleton); the strong state is isomorphic to W(TT_2). The ordinary four tiling states are physically distinct even though the two one-bit states are invisible to all unmarked cover counts.

The ten-site socket W(Q→Q') reads
    H = (1+2t)(1+2u)+(16+8t)(16+8u).
Its exact height table, rows and columns 0,1,2, is
    257   387   517
    387   585   783
    517   783  1049

Two switch directions **inside the same quartet** have zero mixed effect on every unmarked readout at every depth, since the tile profile is affine in t. Independent moves in **different** quartets have mixed difference exactly 68 at the ten-site root. The two mixed-difference contributions are 4 from the one-run product and 64 from the two-bin product. The two kinds of disjointness must not be conflated: disjoint physical arcs can interact through higher path partitions. More generally, the join-and-wrap tree has a polynomial with nonnegative coefficients in q and the individual leaf parameters t; the wrap preserves nonnegative monomial coefficients because the centered difference of a nonnegative-coefficient monomial does. This identifies which leaf response modes are conserved and where products enter.

For uniform binary recursion T_(d+1)=W(T_d→T_d), the orders from quartet leaves are 4,10,22,46,... . With transitive leaves the first heights are 1,257,200118785,17092172751682996922369; with strong leaves they are 5,1049,988568177,136285855692776840341985. The repeated motif grows; it doesn't give a dense height spectrum. In particular orders 3 and 10 with transitive middles have heights 3 and 257, and orders 4 and 11 have heights 5 and 513. They are not another proof of the forbidden counts 7 and 21.

## 3. A marked eleven-site read separates what ten sites hide

Number the ten-site socket 0,...,9, with seam 9→0 and quartets 1,...,4 and 5,...,8. Let A reverse (1,3), B reverse (2,4), and D reverse both, relative to this socket with transitive interiors.

- A and B have the same complete unmarked polynomial, but vertex 1 starts **96 versus 192** Hamiltonian paths. The name of the contact matters.
- Add a common apex (label 10) that beats exactly the vertices selected by binary mask 501 (bit i corresponds to site i). The former tie 387/387 becomes **1411/1413**. This is a two-arc change between the ten-site cores, not one.
- Add instead the common apex of mask 999 to A and D. Their plain heights 387/517 become **1453/1455**, now differing on exactly **one** physical arc, (2,4). Both augmented boards are strong. These are concrete uses of the two adjacent orders 10 and 11; at order 4 it is the same opposite-duad switch square.

Plain singleton insertion before or after an ordinal sum is neutral. Inserting it inside W multiplies only the F(2) contribution by two, which recovers H(n+1)=2H(n)−1 for a fully transitive interior and is a distinct operation for already switched quartets. Choosing the apex's individual contacts is a third operation. It is precisely the one that can reveal the previously unobservable diamond choice. Conversely **a raw unit repair is not recursively stable**: for the 1453/1455 pair the F(2) values are 75788/75552, so wrapping both once changes the difference from +2 to **−234**. An exact-count proof must match further cover coordinates, or keep a physical port that tracks them.

## 4. The older four-reversal ten-site socket extends as well

The [four-backward-arc ten-site source](chanpak_midpoint61_latin_20261125/SEAM.md) (reversals 03,35,58,79) was originally proved with transitive chains at four marks, with each marked block visited at most twice. The same quotient criterion bounds visits after replacing those chains by **any tournaments** with uniform external contacts: a third visit would still need two distinct detours through the same ordinary guard. Normalize its polynomial by replacing each variable X_i=2^(width_i) with F_(T_i)(2)/F_(T_i)(1) and multiplying the entire result by prod_i F_(T_i)(1). A once-visited block contributes H; a twice-visited block contributes F(2)−2H, so this is the original expansion in X_i−2 with the right weights. No change is justified at a mark allowed three visits without adding F(3).

For example, substituting the strong quartet at all four marks gives two 22-site configurations: the two old placements give heights (4·32²−5²)(5+32)²=5573199 and (4·32²−5²)(5²+2·32²)=8439183, respectively. The exact same substitution can use arbitrarily nested quartet trees at each mark; it preserves the two-visit external guard even though the interior seams may be active. This is a different 22-site family from the uniform binary wrapper in §2.

## Exact replay

```js
const check=b=>{if(!b)throw Error("failed")};
function board(n,flips){
  let S=new Set(flips.map(a=>a.join(":")));
  return Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i===j?0:
    +((i<j)!==S.has([Math.min(i,j),Math.max(i,j)].join(":")))));
}
function apex(A,m){
  let n=A.length;
  return A.map((r,i)=>[...r,1-((m>>i)&1)]).concat([Array.from({length:n},(_,i)=>(m>>i)&1).concat([0])]);
}
function h(A,root=null){
  let n=A.length,M=(1<<n)-1,D=Array.from({length:M+1},()=>Array(n).fill(0));
  for(let i=0;i<n;i++)if(root===null||root===i) D[1<<i][i]=1;
  for(let m=1;m<=M;m++)for(let i=0;i<n;i++)if(D[m][i])
    for(let j=0;j<n;j++)if(!(m&(1<<j))&&A[i][j])D[m|1<<j][j]+=D[m][i];
  return D.map(a=>a.reduce((s,x)=>s+x,0));
}
const end=(A,r)=>h(A,r).at(-1);
function f2(A){let v=h(A),M=v.length-1;v[0]=1;return v.reduce((s,x,i)=>s+x*v[M^i],0)}
function strong(A){
  return A.every((r,i)=>{let v=new Set([i]);for(let u of v)A[u].forEach((a,j)=>{if(a)v.add(j)});return v.size===A.length;});
}
const seam=[[0,9]], q=[[1,3],[2,4]], u=[[5,7],[6,8]];
for(let i=0;i<=2;i++)for(let j=0;j<=2;j++)
  check(end(board(10,[...seam,...q.slice(0,i),...u.slice(0,j)]),null)===(1+2*i)*(1+2*j)+(16+8*i)*(16+8*j));
const A=board(10,[...seam,q[0]]),B=board(10,[...seam,q[1]]),D=board(10,[...seam,...q]);
check(end(A,1)===96&&end(B,1)===192);
check([A,B].map(x=>end(apex(x,501),null)).join()==="1411,1413");
const pair=[A,D].map(x=>apex(x,999));
check(pair.every(strong)&&pair.map(x=>end(x,null)).join()==="1453,1455");
check(pair.map(f2).join()==="75788,75552");
```
