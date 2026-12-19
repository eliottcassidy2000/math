# Where the prime-field lift factors the scalars, and what the next layer forgets

2026-12-19. This closes the next original-source edge after the [residue constructor and its relative comparison](https://github.com/eliottcassidy2000/absolute-shtuka/blob/7fcff148528a1034b2e91b82c6630c31dac68f9f/research/heraclitus-source-residue-constructor-and-random-floor-loss.md). Reading-edition main remained at the pinned revision on this pass.

## Source ledger

- [Original M88680:181–207](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M88680.lean#L181-L207) constructs the integral lift from the closed part of the interval model. The image lies between the one-step lower block and the top. Its matrix image joins that lower block; its comap intersects the top.
- [Original M88680:209–217 and 229–236](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M88680.lean#L229-L236), `w209515`: the p-adic scaling hypothesis makes the image of multiplication by p on the one-coordinate top equal the lower block. The embedding sends bottom to that block, so injectivity gives p·top=bottom in the integral lifted model. Then `w063550` extends its scalars to ZMod p, and `w340776` transfers the lift across the resulting order isomorphism.
- [Original M49235:218–240](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M49235.lean#L218-L240), private `w118164`: a one-coordinate bottom image forces q to annihilate each vector of the underlying module. Every element of the scalar quotient kernel is a multiple of q, hence acts as zero. Surjectivity gives a unique factored scalar action on that same carrier; the source next establishes the scalar tower. [Lines 247–252](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M49235.lean#L247-L252), `w063550`, apply this to ZMod n for an arbitrary n with the annihilator hypothesis, not only primes.
- Reading aliases: [nonempty_lift_zmod](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/8e2ccc599a3c57fd94fcc6dfe50b3b353cc9c50a/Edition/P/Auxiliary/I/IntegralLiftsOfClosedSystems.lean#L195-L200) and [exists_scalarExtension_zmod](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/8e2ccc599a3c57fd94fcc6dfe50b3b353cc9c50a/Edition/P/Auxiliary/S/ScalarExtensionOfDimensionTheories.lean#L253-L258).

The scalar quotient is an action on the already lifted *interval* model. It does not identify the one-step interval with a tower, nor prove that replacing p by p² gives a thicker interval model with the intended geometry. The statement for arbitrary n is a factorization under an annihilation hypothesis, not a construction of such a compatible thickening.

## Ordinary two-layer test: the unrecorded data are a carry map

Fix a prime p and framed vector spaces V and W of dimensions a and b over F_p. Consider a short exact sequence of abelian groups 0→V→E→W→0, fixing the two endpoint identifications. The two graded layers separately see only V and W. There is one additional precise linear datum:

```
δ: W → V ,   δ(w) = p·w_tilde .
```

It is well defined because pV=0, and it is F_p-linear. Conversely choose bases of V and W, lift the W generators, and impose p v_i=0 and p w_j=∑ δ_ij v_i, with commuting generators. Each element has a unique residue normal form with coefficients in 0,…,p−1 on the combined basis (the lattice of relations is triangular with diagonal p). This gives exactly the specified extension, and changing any lift of a W basis generator by V does not change its p-multiple. Hence framed equivalence classes are exactly the a-by-b matrices δ. If δ has rank r, reducing the matrix on the two endpoints gives
```
E ≅ (Z/p²)^r ⊕ (Z/p)^(a+b−2r).
```
In particular a global assertion about the two graded layers cannot distinguish the split object from a thicker cyclic carrier. The number of rank-r framed extensions is ∏_(i=0..r−1)(p^a−p^i)(p^b−p^i)/(p^r−p^i): factor a rank-r map into a surjection and an injection and divide by the change of basis in their shared r-space. Any endomorphism preserving the filtration induces F_V and F_W satisfying F_V δ=δ F_W, simply by commuting with multiplication by p. This is a test a thicker comparison with a Frobenius action would have to carry in the ordinary group model, not a claim that the archive's real-valued structures are finite abelian groups.

## Finite rank replay

```js
let total=0,checks=0;
function rank(A,p,a,b){
 A=A.map(x=>x.slice()); let r=0;
 for(let j=0;j<b&&r<a;j++){
  let k=r;while(k<a&&!A[k][j])k++;
  if(k===a)continue;[A[r],A[k]]=[A[k],A[r]];
  const inv=A[r][j]===1?1:2;
  for(let i=r+1;i<a;i++){
   const z=A[i][j]*inv;
   for(let h=j;h<b;h++)A[i][h]=((A[i][h]-z*A[r][h])%p+p)%p;
  }r++;
 }return r;
}
for(const p of [2,3])for(let a=0;a<=3;a++)for(let b=0;b<=3;b++){
 const hist=new Array(Math.min(a,b)+1).fill(0);
 for(let w=0;w<p**(a*b);w++){
  let x=w;const A=Array.from({length:a},()=>Array.from({length:b},()=>{const v=x%p;x=Math.floor(x/p);return v;}));
  hist[rank(A,p,a,b)]++;total++;
 }
 for(let r=0;r<hist.length;r++){
  let u=1n,v=1n,P=BigInt(p);
  for(let i=0;i<r;i++){const j=P**BigInt(i);u*=(P**BigInt(a)-j)*(P**BigInt(b)-j);v*=P**BigInt(r)-j;}
  if(BigInt(hist[r])*v!==u)throw Error("rank census");
  checks++;
 }
}
if(checks!==60)throw Error("replay count");
```
