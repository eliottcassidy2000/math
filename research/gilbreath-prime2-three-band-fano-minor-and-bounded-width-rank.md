# The graph-rank shortcut stops at a three-band window

The [ordinary graph representation for adjacent Pascal phase bands](https://github.com/eliottcassidy2000/math/blob/9be703a462fd3a441e60899e0ade55764c436608/research/gilbreath-prime2-phase-register-two-band-graph-rank.md) preserves the rank of every selection. A three-band window already allows a Fano minor, so **no ordinary graph on any number of vertices can preserve all named subset ranks in general**. Bounded-width elimination still gives an exact uncropped rank. Both statements concern the free phase register, not actual prime routes.

## Fano obstruction using only the two extreme offsets

Let the offset be o=s−d in {0,1,2}; translating the offset window has no effect. Multiply by the common x³ and put y=1+x. Thus at offset o the two original generators become yˢ(1+y)^(3−o), yˢ(1+y)^(2−o). Write eᵢ=y^(3+i). Choose the following rows:

| (s,d) | generators | resulting columns |
|---|---|---|
| (2,0) | X+Y | e₀ |
| (3,1) | X, X+Y | e₀+e₁, e₁ |
| (4,2) | X, X+Y | e₁+e₂, e₂ |
| (3,3) | X, Y | e₀+e₁+e₂+e₃, e₀+e₂ |
| (6,4) | Y | e₃ |

Every depth appears at just one cell, and every cell has at most two named generators. In the abstract odd-view mask model the two-generator spans may be supplied by the two nonwrapped phases 00 and 10, or by both masks of phase 00 for X,Y. This fixture does not assert that those cells and masks occur together on a physical route.

Contract the four-term row. This means quotient by its span, so e₃ becomes e₀+e₁+e₂. The seven survivors are exactly the seven distinct nonzero vectors in F₂³. Their triples have precisely the Fano dependencies; the seven here are an actual Fano plane rather than a numerical echo (compare the [Fano atlas](https://github.com/eliottcassidy2000/numerology/blob/main/atlas/first-42-symmetry-fano-and-finite-pollock.md)).

If a rank-preserving graph existed, contract the corresponding edge. The survivors would be a simple graph of rank three: every single vector is nonzero and no two are parallel. A simple rank-three graph has at most six edges. Indeed in a component of rank r there are r+1 vertices, at most binom(r+1,2) edges, and the component ranks sum to three. This contradicts seven. In particular adding auxiliary vertices to an ordinary incidence graph cannot restore the unrestricted adjacent-band shortcut. This is a width threshold: the fixture uses offset extremes 0 and 2, not all three offsets.

## Exact fallback for arbitrary fixed width

For any offset interval [u,u+W], multiply by x^(u+W+1). Every transformed generator lives in degrees s through s+W+1. Process in increasing s, using the lowest occupied degree as the pivot. A stored pivot made at an earlier s'≤s ends no later than s'+W+1, hence adding it cannot spill past the present upper bound. Each elimination strictly increases the lowest occupied degree and never introduces a bit below s. There are at most W+2 elimination steps per row, with a word of W+2 bits. This takes O(m(W+2)²) elementary bit operations after sorting m rows (or O(m(W+2)) word operations if the width fits in one machine word). Pivots below the current starting degree may be discarded, giving O((W+2)²) active coefficient bits. Each bank can be computed separately on its marked rows. Physical projection and mask cancellation can still lower the actual rank.

The [archived first-hit shadow distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/65f0d4e690c5636a3d81344344c100712fecc94b/abstract-concepts/first-hit-shadow-and-microscopic-read-floor.md) is relevant at the level of certification: keep the information needed for the queried observable. Here the observable is the rank of every subset, not merely the rank of the full bank. The witness gives no unconditional supply of marked phase cells on a prime ribbon.

## Replay

Checks the Fano contraction and compares the width-local algorithm against global GF(2) elimination on 16,384 small fixtures. For brevity the reference stores inactive pivots too.

```js
function local(rows,W){
 const p=new Map;let r=0;
 for(const [s,v] of rows.slice().sort((a,b)=>a[0]-b[0])){
  let z=v;
  for(let j=0;j<=W+1&&z;j++,z>>=1n)if(z&1n){
    const i=s+j;
    if(p.has(i))z^=p.get(i);else{p.set(i,z);r++;break;}
  }
 }
 return r;
}
function gauss(v){const B=new Map;for(let z of v)while(z){const j=z.toString(2).length;if(B.has(j))z^=B.get(j);else{B.set(j,z);break;}}return B.size;}
function row(s,o,W,j){const i=W+1-o;
 function pow(k){let u=0n;for(let t=k;;t=(t-1)&k){u|=1n<<BigInt(t);if(!t)return u;}}
 const X=pow(i),Y=pow(i-1);return [s,[X,Y,X^Y][j]];
}
const C=row(3,0,2,0), A=[[3,0,1],[3,2,0],[2,2,2],[4,2,0],[4,2,2],[3,2,2],[6,2,1]].map(([s,o,j])=>row(s,o,2,j));
const x=([s,v])=>v<<BigInt(s), q=x(C), z=A.map(x).map(v=>v&64n?v^q:v);
if(z.some(v=>!v)||new Set(z).size!==7||gauss(z)!==3)throw Error("Fano");
let b=428137;const rn=n=>{b=(Math.imul(b,1664525)+1013904223)>>>0;return (b>>>12)%n;};
for(let t=0;t<16384;t++){
 const W=rn(12),a=Array.from({length:30},()=>row(rn(80),rn(W+1),W,rn(3)));
 if(local(a,W)!==gauss(a.map(x)))throw Error("band rank");
}
```
