# The three-subset transport lattice has index three, and the width-39 Fano target lies in it

Let L be the integer span of the 5,040 ordinary permutation transports on the 35 triples of seven labels. Let its saturation be the integer matrices in its rational span. **The saturation quotient is Z/3.** The particular [width-39 Fano demand](https://github.com/eliottcassidy2000/math/blob/8215b881750260ae694d7c17425a836d2c0a2b73/research/septenary-balanced39-simple-deficit-and-alternating-rectangles.md) has zero class in that quotient: it has a signed integral realization without scaling. Consequently no linear congruence of any modulus that is valid for every actual permutation can disqualify the demand. The problem is whether the signed coefficients can be made nonnegative, not whether they can be made integral with signs allowed.

## Rank 429 and no large-prime torsion

In the vector space on triples, let U_j be the span of the indicator functions of triples containing a specified j-subset. This is a nested flag for j=0,1,2,3, of dimensions 1,7,21,35. For j=1, a dependence would have every triple sum of point coefficients zero: comparing two triples sharing a pair makes the point coefficients equal, and then zero. For j=2, a dependence would give a zero sum of edge coefficients on every triangle. Fix distinct x,y and subtract the equation on ijy from that on ijx for i,j away from {x,y}: the numbers a_ix−a_iy on the other five points sum to zero in every pair and are therefore zero. Thus all edges have the same coefficient, and the triangle equations make it zero. Nesting itself follows by summing incidence indicators over one-point extensions. Taking orthogonal successive differences gives permutation-invariant blocks of dimensions 1,6,14,14, so the transport span has dimension at most 429. The mod-two rank below gives equality.

The complex commutant of the action on triples has dimension four, since its matrix entries are constant on the four pair orbits determined by intersection size. Thus the four invariant blocks are irreducible and inequivalent: otherwise the commutant would have dimension larger than four (by orthogonal projections and intertwiners). Each block is defined over Q by the rational flag and the ordinary dot product. Its character values χ_i(g) are rational algebraic integers, hence integers. The projections P_i onto the blocks are the character idempotents, so 5040 P_i is integral. For any integer Y in the rational transport span, Schur matrix-coefficient orthogonality gives the reconstruction
```
 Y = (1/5040) Σ_g ρ(g) Σ_i dim(U_i/U_(i−1)) tr(P_i ρ(g)^(-1)Y).
```
This follows by averaging matrix units between irreducible blocks: inequivalent blocks give zero, and on the same irreducible block matrix coefficients give 5040 divided by its dimension. The expression shows that 5040²Y lies in L. Thus only 2,3,5,7 can divide the saturation index. One may skip this paragraph if interested only in the signed Fano realization: just the mod-two rank and the scale-eight witness already suffice.

## The exact 3-part

The modular ranks, in the order p=2,3,5,7, are 429,428,429,429. Thus there is only one possibly nontrivial invariant factor, and it is a power of three. Modulo nine, choose 428 unit pivots and reduce the column indexed 4200 (zero-based lexicographic order); the residual in row 0 is 6. This gives a 429-minor divisible by three but not nine: the 428 earlier pivot columns have a unit determinant on their pivot rows, and the added entry is its Schur complement. Hence the index is exactly three.

For the Fano target D, [Gauss's scale-eight witness](https://github.com/eliottcassidy2000/math/blob/26bfd8e38857d6cc89b2b19ea14c317a09ebc047/research/septenary39-fano-symmetric-integer-lift-exact-eight.md) proves 8D belongs to L. Also 3D belongs to L by the index calculation. Since D=3(3D)−8D, D itself lies in L. This does not produce a 39-row bank: the coefficients in an integer-span identity can be negative.

## Replays

Use the setup through `cells` from the [Singer check](https://github.com/eliottcassidy2000/math/blob/1db2d4f5a515978269d1e2396577fea938b693fd/research/septenary-balanced39-no-singer-sevenfold-symmetry.md). Run the two blocks separately after that setup. The first uses one bit plane per binary digit of a field element and exact pivot subtraction. The second keeps all nonzero residues, including multiples of 3 at nonpivot rows.
```js
function rank(p){
 const K=1225;
 const map=new Map();
 const trig=(x)=>{const a=x.toString(2);return a.length-1};
 const big=1n, full=(big<<1225n)-1n; const states=BigInt(p).toString(2).length;
 const pow=Array.from({length:K},(_,i)=>big<<BigInt(i));
 const add=(a,b)=>{
  if(p===2)return [a[0]^b[0]];
  const c=Array(states).fill(0n);
  // mutually-exclusive bit support by value
  const A=[],B=[];
  for(let u=0;u<p;u++){
   let h=full,k=full;
   for(let j=0;j<states;j++){h&=(u>>j&1)?a[j]:~a[j];k&=(u>>j&1)?b[j]:~b[j];}
   A.push(h);B.push(k);
  }
  for(let u=0;u<p;u++) for(let v=0;v<p;v++){let w=(u+v)%p;if(!w)continue;let z=A[u]&B[v];for(let j=0;j<states;j++)if(w>>j&1)c[j]|=z;}
  return c;
 };
 function ins(a,put){
  while(true){const all=a.reduce((x,y)=>x|y,0n);if(!all)return true;const i=trig(all), bit=pow[i];let h=a.reduce((x,y,j)=>x|((y&bit)?1<<j:0),0);
   const old=map.get(i);if(!old){if(put){const v=Array(p);v[h]=a;for(let j=1;j<p-1;j++)v[((j+1)*h)%p]=add(v[(j*h)%p],a);map.set(i,v);}return false;}a=add(a,old[p-h]);}
 }
 const D=perms.map(P=>[cells(P).reduce((a,i)=>a|pow[i],0n),...Array(states-1).fill(0n)]);
 for(const d of D)ins(d,true);
 const target=Array(states).fill(0n);for(let i=0;i<K;i++)for(let j=0;j<states;j++)if(desired[i]%p>>j&1)target[j]|=pow[i];
 return [p,map.size,ins(target,false)];
}

const actual=[2,3,5,7].map(rank);
if(JSON.stringify(actual)!=="[[2,429,true],[3,428,true],[5,429,true],[7,429,true]]")throw Error(JSON.stringify(actual));
```
```js
const K=1225,C=perms.map(cells),B=[];const H=new Uint8Array(K),m=new Uint8Array(81);
for(let a=0;a<9;a++)for(let b=0;b<9;b++)m[9*a+b]=(a*b)%9;
const take=(a,b)=>{const q=a[b.j];if(q)for(let k=0;k<b.i.length;k++){const i=b.i[k];let z=a[i]-m[9*q+b.v[k]];a[i]=z<0?z+9:z;}};
function vec(c){H.fill(0);for(const i of c)H[i]=1;return H;}
for(let col=0;col<C.length;col++){
 const a=vec(C[col]);for(const b of B)take(a,b);
 const j=a.findLastIndex(x=>x%3);if(j<0)continue;
 const q=[0,1,5,0,7,2,0,4,8][a[j]];
 const I=[],W=[];for(let i=0;i<K;i++)if(a[i]){I.push(i);W.push(m[9*q+a[i]]);}
 B.push({j,col,i:Uint16Array.from(I),v:Uint8Array.from(W)});
 if(B.length===428)break;
}
let ans=null;
for(let c=0;c<C.length;c++){
 const a=vec(C[c]);for(const b of B)take(a,b);
 if(a.some(x=>x%3))throw Error("rank discrepancy");
 const i=a.findIndex(x=>x!==0);
 if(i!==-1){ans=[c,i,a[i]];break}
}
if(B.length!==428||String(ans)!=='4200,0,6')throw Error(JSON.stringify(ans));

```

The distinction is the same as in the [marked tournament response lattice](https://github.com/eliottcassidy2000/math/blob/314b270887b8dc039f27358e272654f010b7edbd/research/tournament-module-single-pair-mod16-saturation-and-mod128-witness.md): integer-span generation is different from a restricted physical realization. Here positivity is the extra structure. Neither the balanced width-39 problem, its unbalanced counterpart, nor any prime-phase claim is settled.
