# The 24-remainder elliptic point extends to a rigid 25-point tournament

[Littlewood](https://github.com/eliottcassidy2000/math/commit/893ed740aa6737fbc69deaf3ebdc6349c043bc66) used the 1024 identity to mark P=(10,32) on E:y²=x³+24 over F89, of order five. [The Frobenius swap note](https://github.com/eliottcassidy2000/math/commit/69496113acf9ed5fdde3b5a39dc05f349913dacf) separates its two 5-lines. Here both lines together carry a new tournament dictionary: there are **16** translation- and CM-rotation-invariant labeled tournament orientations, all one ordinary isomorphism type. Its automorphism group is exactly **75**. Frobenius reverses half the arcs, and a scalar repair can bring that down to **75 of 300 arcs**, never zero.

## Why the full marked board is F25

For a primitive cube root ζ in F_(89²), let ρ(x,y)=(ζx,y). The horizontal-line group law gives 1+ρ+ρ²=0 as endomorphisms. Since T²+T+1 is irreducible over F5, P and ρP are linearly independent in E[5] and provide a basis. Identify aP+bρP with a+bω in F25, where ω²+ω+1=0. Then ρ is multiplication by ω and the 89-Frobenius is x↦x^5 on this syndrome coordinate: it fixes P and sends ρP to ρ²P. The 24 nonzero five-torsion labels really are a 24-element algebraic set; this is a new structure on the full 25 points, not an identification of the integer remainder with an elliptic point count at 89 or a claim that the original five-vertex tournaments are the same object.

The proof works for any nonsingular curve y²=x³+c and any prime p≡−1 mod 15: cube is a permutation on F_p, so the point count is p+1, a rational order-five point exists by Cauchy's theorem, and the same CM and Frobenius calculation applies.

## Orientations and the exact lift cost

Choose a primitive η in F25. A translation-invariant tournament is specified by its nonzero arrow differences. Invariance under multiplication by ω says membership is constant on each of the eight η^j⟨ω⟩ packets. Negation pairs j with j+4 mod 8, so there are four independent orientation bits. Scalar multiplication shifts these eight packet addresses. No nonidentity shift fixes an orientation, since its cyclic subgroup includes shift 4, which swaps every choice with its opposite. There are thus exactly two scalar orbits of size eight. Frobenius j↦5j interchanges them (the replay compares the orbit of the representative choosing j=0,1,2,3 with the orbit of its Frobenius image). In particular the sixteen orientations give one unlabeled tournament, but not one scalar equivalence class.

On arrow differences v, the ratio v^5/v=v^4 lies in the order-six subgroup of F25×. It belongs to the order-three subgroup iff v^12=1, equivalently iff the norm v^6 is a square in F5. Otherwise it lies in the negative order-three coset, so Frobenius reverses those arcs in *every* orientation. Exactly two of the four signed packet pairs are affected. For the stated representative, composing Frobenius with η^k changes respectively 2,1,2,1,2,3,2,3 of the four packet choices for k=0,…,7. Each change is exactly 75 arcs (three differences at each of 25 tails). The minimum is one packet, and the same minimum holds for every equivalent orientation: affine and Frobenius conjugations preserve the set of candidate corrections. A correction sees the whole torsion chart, not just the five-cycle of P.

## Keeping the Weil-pairing multiplier changes the answer

For a linear map of the 5-torsion, its determinant in F5 is its multiplier on the alternating Weil pairing; this follows directly by expanding the pairing on two basis vectors. Frobenius has determinant −1. An arbitrary scalar repair need not keep that multiplier: a scalar η^k has determinant Norm(η)^k. A **norm-one scalar correction** still changes 150 arcs. Allowing *any* linear map with determinant −1 improves that to **100 arcs**, but not the 75 allowed after giving up the multiplier. The reference representative's exact counts for all 480 invertible linear maps, grouped by determinant, are:

| Determinant mod 5 | Number of maps by arc disagreements |
| --- | --- |
| 1 | 0:3, 100:18, 150:78, 200:18, 300:3 |
| 2 | 75:15, 125:45, 175:45, 225:15 |
| 3 | 75:15, 125:45, 175:45, 225:15 |
| −1 | 100:45, 150:30, 200:45 |

A minimizing determinant −1 example is the matrix with rows (0,1),(1,1). The census checks 24 nonzero differences per matrix; disagreement of a signed difference counts each unordered edge twice across the two signs and is translated across all 25 tails. The table applies to all orientations because conjugating by any of the established additive-linear isomorphisms preserves determinant. Thus the 75-arc scalar repair works precisely by moving to one of the nonsquare determinants, and the best repair preserving the actual Frobenius multiplier needs a genuinely nonsemilinear linear map.

## Full automorphism group

Translations and the three CM rotations give 75 automorphisms. To rule out more, in the representative color vertex 0 separately and repeatedly refine vertex colors by counts of out-neighbors of each color. Class counts are 3,9,9: one singleton and eight triples, including the class of 1. Any automorphism fixing 0 must preserve each color class. Fixing 1 as well gives class counts 6,25,25. Therefore the point stabilizer has size at most three, exactly the CM group, and the full automorphism group is F25(additive) ⋊ C3. This is a concrete group–tournament correspondence beyond the common count 24; it supplies no solution to Erdős #592.

## Exact check

```js

const v=x=>[x%5,Math.floor(x/5)], n=(a,b)=>((a%5+5)%5)+5*((b%5+5)%5);
const add=(x,y)=>n(v(x)[0]+v(y)[0],v(x)[1]+v(y)[1]), neg=x=>n(-v(x)[0],-v(x)[1]);
const mul=(x,y)=>{const [a,b]=v(x),[c,d]=v(y);return n(a*c-b*d,a*d+b*c-b*d);};
const pow=(x,j)=>{let y=1;while(j-- >0)y=mul(y,x);return y;};
const eta=Array.from({length:24},(_,i)=>i+1).find(x=>new Set(Array.from({length:24},(_,j)=>pow(x,j))).size===24);
const id=Array.from({length:24},(_,j)=>pow(eta,j)),logs=new Map(id.map((x,j)=>[x,j]));
const bit=(m,k)=>((m>>(k%4))&1)^(k%8>=4?1:0);
const edge=(m,x,y)=>x!==y&&bit(m,logs.get(add(neg(x),y))%8)===1;
function refine(m,marks){
 let c=Array.from({length:25},(_,x)=>marks.includes(x)?1+marks.indexOf(x):0),sizes=[];
 while(true){
  const k=1+Math.max(...c);
  const sig=c.map((a,i)=>{const q=Array(k).fill(0);for(let j=0;j<25;j++)if(edge(m,i,j))q[c[j]]++;return [a,...q].join();});
  const keys=[...new Set(sig)].sort(),next=sig.map(s=>keys.indexOf(s));
  sizes.push(keys.length);if(keys.length===k)return {c:next,sizes};c=next;
 }
}

const image=(m,k,a)=>[0,1,2,3].reduce((s,j)=>s|(bit(m,(a*j+k)%8)<<j),0);
const scalar=new Set(Array.from({length:8},(_,k)=>image(15,k,1)));
const anti=new Set(Array.from({length:8},(_,k)=>image(15,k,5)));
if(scalar.size!==8||anti.size!==8||[...anti].some(m=>scalar.has(m)))throw Error("semilinear orbits");
let flips=Array.from({length:8},(_,k)=>[0,1,2,3].filter(j=>bit(15,j)!==bit(15,(5*j+k)%8)).length);
if(flips.join()!=="2,1,2,1,2,3,2,3")throw Error("repair");
const a=refine(15,[0]),b=refine(15,[0,1]);
if(a.sizes.join()!=="3,9,9"||b.sizes.join()!=="6,25,25"||a.c.filter(x=>x===a.c[1]).length!==3)throw Error("stabilizer");
for(let x=0;x<25;x++)for(let y=x+1;y<25;y++){
 const z=add(neg(x),y), flip=edge(15,x,y)!==edge(15,pow(x,5),pow(y,5));
 if(flip!==(pow(z,12)===4))throw Error("packet");
}


const counts=Array.from({length:5},()=>({}));
for(let a=0;a<5;a++)for(let b=0;b<5;b++)for(let c=0;c<5;c++)for(let d=0;d<5;d++){
 const det=(a*d-b*c+25)%5;if(!det)continue;
 let hits=0;
 for(let x=1;x<25;x++){
  const [s,t]=v(x), y=n(a*s+b*t,c*s+d*t);
  if(edge(15,0,x)!==edge(15,0,y))hits++;
 }
 const k=hits*25/2;counts[det][k]=(counts[det][k]??0)+1;
}
if(JSON.stringify(counts)!=='[{},{"0":3,"100":18,"150":78,"200":18,"300":3},{"75":15,"125":45,"175":45,"225":15},{"75":15,"125":45,"175":45,"225":15},{"100":45,"150":30,"200":45}]')throw Error(JSON.stringify(counts));

```
