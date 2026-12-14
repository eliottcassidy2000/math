# Two banks suffice in every residue degree for the one-seam marked compiler

The [one-seam vertex compiler](https://github.com/eliottcassidy2000/math/blob/aa6ccc967ed1a8d1f10b1a45b0be354949a3b4d0/research/one_seam_linear_vertex_integral_frobenius_compiler_20261214.md) uses a restricted alphabet of e+1 powers and a number of reserved bits that may grow with the residue degree e. If the alphabet can be chosen among *all* nonzero Teichmüller marks, only one reserved bit is needed in every degree e≥2. This changes bank storage and vertex/complex-height constants, not the ordinary Chan–Pak count target.

## Two-bank theorem

Let A=W(F_(2^e)), e≥2, with unramified Frobenius φ. Choose a fixed palette S⊆F_(2^e)^× such that S+S=F_(2^e), and use the Teichmüller lifts of its elements. One may take the whole nonzero field, since for any a one may choose x different from 0 and a, and take y=a+x. Zero is encoded by two equal nonzero marks. We may arrange 1∈S by scaling S by the inverse of any of its elements, preserving coverage.

Given v∈1+2A, choose the unique u with u²/φ(u)=v (on each graded piece the map is −φ, hence the inverse exists by induction and completeness). Use the same physical one-reversed-arc tournament: two endpoints, K precision bits and **one** fixed reserved bit. A path using the reversal corresponds to a subset of internal vertices; the ordinary path count is exactly 1+2^(K+1). The board has K+3 vertices. The sorted path and the initial stage get mark 1, and new sites in the Kth layer, K≥2, split into two banks of size 2^(K−1), selected by the reserved bit. Extend each old path by padding its new bit with zero and retain its mark.

If the next error digit in u is a, choose x,y∈S with x+y=a and give their lifts to the two banks. The added marked sum is 2^(K−1)([x]+[y]), which gives exactly that digit and changes no earlier one. This uses two labels at each stage in the same frame. All roots of unity lie in one cyclotomic integer ring with an embedding into A; its global squaring automorphism induces φ. Thus the complex absolute values of the integral marked sum and its numerator u_K²−φ(u_K) are bounded by H_K and H_K²+H_K on every embedding, as before, now with H_K independent of e. One uniform bank of this size cannot realize digit zero with nonzero root-of-unity marks. This lower bound is for the uniform-bank, online update architecture, not for all possible markings or initial choices.

## Small fixed alphabets and why two-bank compression costs label options

A fixed palette for all digits is exactly a difference basis of the additive elementary abelian group, with zero omitted; translation by a missing element removes zero without changing pair sums. This is the classical [difference basis problem](https://arxiv.org/abs/1704.02471). A fixed set of s labels needs binomial(s,2)≥2^e−1, since each nonzero digit uses distinct labels. If e≥4, split the space into complementary subspaces U,V with both dimensions at least two. Then (U∪V) without zero covers all sums: mixed terms choose one from each, and pure terms split into two nonzero elements of their own subspace. Taking balanced dimensions gives 2^floor(e/2)+2^ceil(e/2)−2 labels. Thus the original e+1 alphabet cannot in general retain the new two-bank format. Bank count and alphabet size are genuinely separate costs.

The exact minimal palette sizes for e=2,3,4,5,6 are respectively 3,5,6,10,14. Finite replay below. Any successful palette spans its dimension affinely and can be normalized by translation and a linear change of basis to contain 0 and the standard basis, exhaustively searched. The pruning only uses the number of remaining unordered pairs. Translating a winning normalized set by any missing vector yields an all-nonzero palette, then scaling if needed includes the element 1. The identification with a radius-two binary linear covering code is precise: after normalizing with 0, put the other palette elements into the parity check matrix as columns. Every syndrome is a sum of at most two columns. The equivalence concerns the allowed marked digits, not exact ordinary tournament counts.

For the proof discussion, compare [the marked parity test](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/marked-ray-escape/rule90-marked-triangle-exact-local-height.md), [the disjoint dyadic addresses](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/dyadic-phase-basis-disjoint-norm-addresses.md) and [the anchored face-fiber equality test](https://github.com/eliottcassidy2000/math/blob/bd9db336f3d6ea76b086c22e9460f0f86ef403e8/research/weil_gilbreath_anchored_face_floor_equality_classification_20261214.md). A binary shadow and a fixed geometry need not determine the marked lift. Here the marked lift is cheap once a richer alphabet is allowed; there is still no consequence for the actual-prime Gilbreath wall, the general Chan–Pak spectrum or an absolute shtuka.

```js
function diffBasis(e,s){
 const n=1<<e,B=[0,...Array.from({length:e},(_,i)=>1<<i)],A=Array.from({length:n},(_,i)=>i).filter(x=>!B.includes(x));
 const C=new Uint8Array(n);let seen=0;
 for(let i=0;i<B.length;i++)for(let j=i+1;j<B.length;j++){const z=B[i]^B[j];if(!C[z]++)seen++;}
 let checked=0;
 function go(p){
  const k=s-B.length;
  if(k===0){checked++;return seen===n-1?B.slice():null;}
  if(n-1-seen>k*B.length+k*(k-1)/2)return null;
  for(let j=p;j+k<=A.length;j++){
   const x=A[j];for(const b of B){const z=x^b;if(!C[z]++)seen++;}
   B.push(x);const f=go(j+1);if(f)return f;B.pop();
   for(const b of B){const z=x^b;if(!--C[z])seen--;}
  }
  return null;
 }
 const f=go(0);return {e,s,checked,basis:f&&f.map(x=>x^Array.from({length:n},(_,i)=>i).find(x=>!f.includes(x)))};
}

const sizes=[];
for(let e=2;e<=6;e++)for(let s=2;s<16;s++)if(s>=e+1&&s*(s-1)/2>=(1<<e)-1){
 const a=diffBasis(e,s);if(!a.basis)continue;
 const S=new Set();for(const x of a.basis)for(const y of a.basis)S.add(x^y);
 if(a.basis.includes(0)||S.size!==(1<<e))throw Error("bad alphabet");
 sizes.push(s);break;
}
if(String(sizes)!=="3,5,6,10,14")throw Error(sizes);
```
