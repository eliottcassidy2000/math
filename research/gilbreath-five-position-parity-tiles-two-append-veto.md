# Five-position parity tiles strictly strengthen the two-append veto

The [four-position integer tile](https://github.com/eliottcassidy2000/abstract-structures/blob/da80947df07d5ffb3159b3c52a4455295a6b7bb9/research/gilbreath-rooted-previous-edge-height-staircase.md) and the [parity-residual matching veto](https://github.com/eliottcassidy2000/math/blob/74e68584c85886e42bba68766c0a43aed95e3024/research/ramanujan-gilbreath-parity-residual-matching-veto.md) leave a small local gap. A tile with four consecutive drivers has an exact **parity-specific** sum bound, evaluable at a constant number of candidate centers. Allowing five-position tiles in the best disjoint tiling can certify two-append renewal even when **every** tiling with tiles of at most four positions fails, including ones that already use exact parity-specific short-tile costs.

This is a synthetic rooted result and a stronger certificate, **not** a longer certificate on actual prime prefixes or a proof of Gilbreath.

## Four drivers, five positions

Let (a,b,c,d) be nonnegative integer drivers. The five values are (x,y,z,w,v), with y=|x−a|, z=|y−b|, w=|z−c|, v=|w−d|. Prescribe parity p of z; given the drivers, this also prescribes all four other parities. Set

    L_b(z)= b−z if 0≤z≤b, otherwise b+z.

The exact least five-value sum at a fixed z is

    z + a+d + 2 L_b(z)·1_[L_b(z)>a] + 2 max(0,|z−c|−d).

Indeed the smallest nonnegative preimage y of z under the b-fold is L_b(z). The minimum of x+y given y is a for y≤a and a+2y otherwise, a nondecreasing function, so the smallest y gives the optimal left pair. The right pair is forced and has sum d+2 max(0,|z−c|−d). These left and right choices meet at the same z and attain the formula.

To minimize it over z≥0 of the specified parity, check only the nonnegative parity-p integers within one of the following candidate addresses:

    0, b, b+1, b−a−1, b−a, a−b, a−b+1, c−d, c+d.

Here “within one” means distance at most one from an address. The list includes both sides of each discrete jump and the endpoints or bends of every affine interval. A linear function on a two-spaced finite interval minimizes at one endpoint, and the final ray is increasing. This gives a constant-size exact calculation, independent of driver magnitudes.

## Parity-aware tiling and a strict rooted witness

For each suffix and each starting parity, tile its value positions into disjoint consecutive blocks of length at most five, each weighted by the exact minimum for that tile's drivers and forced parity. The boundary driver between tiles is not charged, but its parity still determines the next tile's starting parity. A backwards maximum-weight segmentation gives a valid global mass lower bound even when tile minimizers cannot all occur together. Minimize that bound over the two starting parities. The scan is linear for fixed tile size; the five-value formula does not require a height cutoff.

Use the rooted half-gap word (1,1,1,1,1,2,7,11,3,10). Its prefix edges are all hole-free and its final right edge is

    A = (10,7,1,3,0,0,0,2,1,1),    ceiling 26.

At gate zero, the new tail starts at z₂ and uses interior drivers (1,3,0,0,0,2,1,1). The best tiling bound with exact parity-specific tiles of at most four positions is **8**; to protect height 10 it would need 9. Allowing the five-position tile makes the bound **10**. All later gates pass as well. The [two-append criterion](https://github.com/eliottcassidy2000/math/blob/f41751c5550fa504ac8882206b58c914b3089701/research/gauss-gilbreath-two-append-matching-veto.md) now certifies every first half-gap x from 0 through 26: if Z is the resulting edge, use z_i−z_(i+1)≤a_i, so it suffices that Σ_(j≥i+2)z_j≥a_i−1. The last new entry is at most one because the first append passes. Literal enumeration confirms all 27 new edges are hole-free. The positive physical choices form the subset x≥1.

## Replay

```js
function small(a,p){
 let R=Infinity,S=a.reduce((x,y)=>x+y,0);
 for(let x=p;x<=S+2;x+=2){
   let y=x,v=x;
   for(const b of a){y=Math.abs(y-b);v+=y;}
   R=Math.min(R,v);
 }
 return R;
}
function five(a,b,c,d,p){
 let R=Infinity;
 for(const i of [0,b,b+1,b-a-1,b-a,a-b,a-b+1,c-d,c+d])
   for(let z=i-1;z<=i+1;z++)if(z>=0&&z%2===p){
     const l=z<=b?b-z:b+z;
     R=Math.min(R,z+a+d+(l>a?2*l:0)+2*Math.max(0,Math.abs(z-c)-d));
   }
 return R;
}
function tile(a,k){
 const n=a.length+1,R=Array.from({length:n+1},()=>[0,0]);
 for(let i=n-1;i>=0;i--)for(let p=0;p<2;p++){
   let q=p;
   for(let size=1;size<=Math.min(k,n-i);size++){
     const B=a.slice(i,i+size-1);
     const score=size===5?five(...B,p^((B[0]+B[1])&1)):small(B,p);
     q^=a[i+size-1]&1;
     R[i][p]=Math.max(R[i][p],score+R[i+size][q]);
   }
 }
 return Math.min(...R[0]);
}
const upd=(A,x)=>{const O=[x];for(const a of A)O.push(Math.abs(a-O.at(-1)));return O;};
const ok=A=>{let r=1;for(let i=A.length-1;i>=0;i--){if(A[i]>r)return false;r+=A[i];}return true;};
for(let a=0;a<9;a++)for(let b=0;b<9;b++)for(let c=0;c<9;c++)for(let d=0;d<9;d++)
 for(let p=0;p<2;p++)if(five(a,b,c,d,p)!==small([a,b,c,d],p^((a+b)&1)))throw Error("tile");
let A=[];
for(const x of [1,1,1,1,1,2,7,11,3,10]){A=upd(A,x);if(!ok(A))throw Error("rooted prefix");}
if(A.join()!=="10,7,1,3,0,0,0,2,1,1"||tile(A.slice(2),4)!==8||tile(A.slice(2),5)!==10)throw Error("strictness");
if(!A.slice(0,-1).every((a,i)=>a<=1+tile(A.slice(i+2),5)))throw Error("gate");
for(let x=0;x<=26;x++)if(!ok(upd(A,x)))throw Error("renewal");
```

The exhaustive local cases in the replay compare with all possible first values up to the sum of the drivers plus two; beyond the sum all folds are on their increasing branch. In applications, precompute the one- through four-position costs for a bounded driver alphabet and use the five-position formula directly. The [zero-run capacitated matching improvement](https://github.com/eliottcassidy2000/math/blob/ce156015df9b294bf48946aa5cc61f43405e3f9c/research/gilbreath-zero-run-capacitated-parity-matching.md) exploits a different relaxation. The comparison here is to the exact short-tile segmentation, not a claim of pointwise dominance over every possible longer-range certificate.
