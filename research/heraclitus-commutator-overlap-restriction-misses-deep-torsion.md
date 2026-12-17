# A commutator overlap creates torsion its ambient graph cannot restrict onto

[Riemann's marked commutator loop](https://github.com/eliottcassidy2000/math/blob/6acf413fa76466e4fc2b118c57ea2ab5e7f17d0d/research/marked-overlap-commutator-torsion-depth.md) gives a product-depth torsion class over Z. Its order is not the amount seen by restriction **from the original bouquet**. Only the last generator's depth survives that restriction, and a free part of the restriction depends on the first split in the bracketing even when all bracketings have identical monodromy.

Take n≥2 ordered generators g_i with coefficients T_i=I+c_i E_(i,i+1), all c_i nonzero integers. Write C=∏c_i, D=C/c_n and B=C/c_1. Any ordered binary commutator W has monodromy I+C E_(1,n+1). With the marked bases, H¹(W)=Z^n⊕Z/C on the pulled-back loop, with the torsion in coordinate 1. Input classes on the bouquet are 1-cocycles determined by vectors x_i=z(g_i) modulo coboundary. The precise restriction is as follows:

* Its torsion coordinate in Z/C is **D (x_n)_n mod C**, independent of the bracketing. Its projected image has order |c_n| and its missing quotient is Z/|D|. Even free cocycles on the bouquet cannot contribute any more to this marked coordinate.
* The other target coordinates are zero except possibly coordinate 2. It is **−B (x_1)_(n+1)** if the root's left child is the single first generator, and zero if the left child is a commutator. Hence [[g₁,g₂],g₃] and [g₁,[g₂,g₃]] have identical loop monodromy and torsion, but different free restriction images.

At p, if c_i=p^a then the isolated loop has length na, the image has length a and the missed quotient has length (n−1)a. These statements are integral. Over an unramified Witt ring the same integer transitions also commute with coefficient Frobenius; this is not a claim about the sought geometric Frobenius of an absolute shtuka.

## Proof

Use the left convention z(uv)=z(u)+T_u z(v). If U,V are the left and right subwords spanning adjacent intervals [l,m], [m+1,r], write α and β for their respective coefficient products. Expanding the cocycle on their commutator gives

    z([U,V]) = (I−T_U T_V T_U^−1) z(U)
                + (T_U−T_[U,V]) z(V)
              = (−β E_(m+1,r+1)−αβ E_(l,r+1)) z(U)
                + (α E_(l,m+1)−αβ E_(l,r+1)) z(V).

Its top coordinate modulo αβ is α times the top coordinate of z(V). Recurse down the right spine: the only term left modulo C is D(x_n)_n. The only possible non-top component is −β times coordinate r+1 of z(U). Every generator in U acts trivially on that coordinate, and a commutator has zero abelianization there. Hence the component vanishes unless U is the first leaf at the root, when it is exactly the stated value. The two surviving input coordinates, when both occur, can be chosen independently. Coboundaries have the form ((T_i−I)v)_i, and this formula sends them to (T_W−I)v. In particular the source torsion generators are coordinate i in component i; only the last maps nontrivially to the target torsion, again giving its full projected image.

More generally adding a **redundant** named edge with transport T_w to the bouquet while retaining all original loop equations adds no torsion, for any word w. The cocycle formula writes T_w−I as an integral linear combination of the original differential rows (with matrix coefficients); subtract that combination from the added row. The cokernel just gains a free copy of the fiber. The same argument works after transporting by any tensor power. Pullback to the commutator alone, adding a redundant edge to the whole system, and attaching a two-cell that forces w=1 are therefore three different operations.

The example complements the [tensor-degree Smith law on a marked overlap](https://github.com/eliottcassidy2000/math/blob/b048c139a24fbc17470ff17bd009e47aedd28855/research/heraclitus-hypergraph-overlap-unipotent-tensor-smith.md). Keeping just the cokernel on each named loop is not enough here: even two loops with the same transport can have different comparison maps from the common coefficient object. The cocycle proof is a local diagnostic, not a recovery of the unpublished definition.

## Replay

```js
const br=(i,j)=>i===j?[i]:Array.from({length:j-i},(_,t)=>br(i,i+t).flatMap(a=>br(i+t+1,j).map(b=>[a,b]))).flat();
const inv=w=>w.slice().reverse().map(x=>-x);
const word=b=>{if(typeof b==="number")return[b];const a=word(b[0]),c=word(b[1]);return [...a,...c,...inv(a),...inv(c)];}
const eye=d=>Array.from({length:d},(_,i)=>Array.from({length:d},(_,j)=>BigInt(i===j)));
const zero=d=>eye(d).map(r=>r.map(()=>0n));
let checks=0;
for(let n=2;n<=6;n++)for(const b of br(1,n))for(let mode=0;mode<3;mode++){
 const d=n+1,c=Array.from({length:n},(_,i)=>mode===0?2n:mode===1?BigInt(2+i):BigInt((2+i)*(i%2?-1:1)));
 const C=c.reduce((x,y)=>x*y,1n),B=C/c[0],E=C/c[n-1];
 const A=eye(d),D=Array.from({length:n},()=>zero(d));
 for(const x of word(b)){
  const j=Math.abs(x)-1;
  if(x<0)for(let i=0;i<d;i++) A[i][j+1]-=c[j]*A[i][j];
  for(let i=0;i<d;i++)for(let k=0;k<d;k++)D[j][i][k]+=BigInt(Math.sign(x))*A[i][k];
  if(x>0)for(let i=0;i<d;i++) A[i][j+1]+=c[j]*A[i][j];
 }
 for(let i=0;i<d;i++)for(let k=0;k<d;k++)if(A[i][k]!==BigInt(i===k)+(i===0&&k===n?C:0n))throw Error("monodromy");
 for(let j=0;j<n;j++)for(let i=0;i<d;i++)for(let k=0;k<d;k++){
  const v=D[j][i][k];
  if(i===0){if((v-(j===n-1&&k===n-1?E:0n))%C!==0n)throw Error("torsion");}
  else if(v!==(i===1&&j===0&&k===n&&typeof b[0]==="number"?-B:0n))throw Error("free");
 }
 checks++;
}
if(checks!==192)throw Error(checks);
console.log(checks,"bracket and coefficient replays");
```
