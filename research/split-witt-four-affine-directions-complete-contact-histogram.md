# Complete named contact-load spectrum for four coplanar directions at dimension 16

Fix the linear extended Hamming shore of Q₁₆ and four allowed directions forming an affine plane. The exact [Latin-hypercube dictionary](https://github.com/eliottcassidy2000/math/blob/5674357b8caf12527f1817ae8723f3a717742dad/research/split-witt-four-affine-directions-latin-hypercubes.md) gives two independent ternary order-four quasigroup tables. Each local table produces a four-entry **direction** histogram after subtracting the input syndrome sum. This gauge correction is essential: before it all Latin outputs are trivially balanced.

If F is one local table, define h_j(F)=#{x∈F₂²×F₂²×F₂² : F(x)+x₁+x₂+x₃=j}. Each table cell represents 16 named contacts. The full named direction-load polynomial, in units of 16, is
```
( Σ_F z_0^h_0(F) z_1^h_1(F) z_2^h_2(F) z_3^h_3(F) )².
```
Choose a linear complement to the direction plane for the outer representatives, so both blocks have this same polynomial with no syndrome offset. Each admissible parity profile gives the same 16-fold multiplicity per cell. This formula counts partners, not isometry classes.

The local table has 89 named profiles in 11 sorted shapes. The complete global polynomial has **1,533 named profiles**, or **102 sorted shapes**. Exactly **801,941,272** opposite shores have 512 contacts in each of the four directions. Of those, **749,007,424** already balance on each block separately. The remaining **52,933,848** balance by cancellation between the blocks. For example, sorted local shape (32,32,0,0) can balance with its named complement (0,0,32,32), even though its local support does not contain all four directions.

| Sorted local profile (units: 16 contacts) | Number of tables |
|---|---:|
| (64,0,0,0) | 4 |
| (56,8,0,0) | 96 |
| (48,16,0,0) | 336 |
| (40,24,0,0) | 672 |
| (36,12,12,4) | 1,152 |
| (32,32,0,0) | 420 |
| (28,28,4,4) | 1,344 |
| (24,24,8,8) | 7,008 |
| (24,16,16,8) | 576 |
| (20,20,12,12) | 16,320 |
| (16,16,16,16) | 27,368 |

Sorting in this table is only for display; the squaring uses the named histogram. The balanced total is Σ_h n_h n_(32−h), where 32−h is componentwise and n_h counts local tables. A histogram with a component greater than 32 cannot appear in a balanced global partner, but several strongly unbalanced local shapes can. This is a finite analogue of the distinction between a pooled charge and independently balanced charts; it does not concern the larger eight-direction menu or arithmetic descent.

## Standalone enumeration and exact convolution

A partial assignment tracks used symbols on each coordinate line. Each candidate fills exactly one address and is rejected precisely if it repeats a symbol on a line already partially filled. At a leaf every line has its four different symbols. Thus the search visits each labelled Latin cube exactly once, with no quotient or weighted orbit sampling. The convolution counts ordered choices because the two parity profiles are named.

```js
function Q(l) {
 const N=4**l,A=new Uint8Array(N); A.fill(4);
 const mask=new Uint8Array(N*l);
 const lines=Array.from({length:N},(_,x)=>Array.from({length:l},(_,j)=>j*N+x-(x>>>(2*j)&3)*4**j));
 const hist=new Map();
 function go(x) {
  if(x===N){const h=[0,0,0,0]; for(let y=0;y<N;y++){let z=0;for(let j=0;j<l;j++)z^=y>>>(2*j)&3; h[A[y]^z]++;}const k=h.join(',');hist.set(k,(hist.get(k)??0)+1);return;}
  let used=0;for(const k of lines[x])used|=mask[k];
  for(let b=1;b<16;b<<=1)if(!(used&b)){
   for(const k of lines[x])mask[k]^=b;
   A[x]=Math.log2(b);go(x+1);
   for(const k of lines[x])mask[k]^=b;
  }
 }
 go(0);return hist;
}

const h=Q(3), names=new Set(), shapes=new Set();
let balanced=0;
for(const [a,n] of h){
 const v=a.split(',').map(Number);
 balanced+=n*(h.get(v.map(x=>32-x).join(','))??0);
 for(const b of h.keys()){
  const w=b.split(',').map((x,i)=>Number(x)+v[i]);
  names.add(w.join(','));
  shapes.add(w.slice().sort((a,b)=>a-b).join(','));
 }
}
if([...h.values()].reduce((a,b)=>a+b,0)!==55296 || h.size!==89 ||
   names.size!==1533 || shapes.size!==102 || balanced!==801941272 ||
   h.get("16,16,16,16")!==27368)throw Error("Latin profile census");

```
