# Cao's polygonal contour and the K5–K3,3–Petersen determinant dictionary

## What actually changes in the preprint

I read Hanmo Cao's [preprint](https://zenodo.org/records/25076386/files/main.pdf?download=1), also indexed at [the submitted Hexagon identifier](https://hexagonmath.org/2612.03660), against [Davidson's determinant paper](https://arxiv.org/abs/2612.06858). Cao keeps the rational-minor selection from Davidson in the proof of Theorem 5.1. The new analytic choice is an admissible monotone polygonal contour in Definition 3.1 and Theorem 3.2. In §5.2, each of 39,688 height cells is kept inside one contour segment, and tested against 42 degree knots; affine interpolation in the degree coordinate fills the remaining constraints. The paper reports its margin of about 0.4299 from the certified arithmetic and analytic exponents. This source check did not rerun the full arithmetic and analytic certificate or independently resolve the dependencies identified in the paper.

The geometric move here is a path of admissible contour segments; **the preprint does not use the three graphs as that path or as the zeta-value indices.** In Proposition 6.2, its optional arithmetic refinement does use determinant multilinearity and Laplace expansion to retain which row and column subsets belong to each local class. That gives a precise place for an archive analogy: local tests of named contributions are not automatically equivalent to a faithful global register. Here is an exact small determinant model of the distinction.

## The three roles, and one global equality

The [archived Pollock port dictionary](https://github.com/eliottcassidy2000/math/blob/0c55e0b6a5453c5561af29d2086611d038631389/05-knowledge/results/petersen_pollock_chanpak_20261208/POLLOCK-PORTS.md) indexes the ten two-slot ports by the edges of K5. Pairwise disjoint ports are adjacent in Petersen. Mark a sixth vertex and marry it to the unused slot: a Petersen edge then labels one of the fifteen perfect matchings of K6. Finally, a 3+3 cut selects six perfect matchings of K3,3, which are a six-cycle of Petersen edges in this label system. This is not a planar duality between K5 and K3,3.

Take a skew-symmetric 6×6 matrix X. For a 3+3 cut A|B, with both sides listed in increasing order, let τ be the sign of the concatenation (A,B) relative to global order. Define the cut read as −τ det X_(A,B). Interchanging the two sides leaves this value unchanged. Inside the Pfaffian, it is exactly the sum of the signed monomials for matchings crossing that cut: permuting to (A,B) gives the block Pfaffian sign (−1)³. Each perfect matching crosses exactly four of the ten unordered cuts, by choosing one endpoint from each of its three edges, modulo global interchange. Therefore the sum of the ten cut reads is **four times Pf(X)**. The total is recoverable even though the whole matching ledger is not.

## Exact information loss in this model

With the Pfaffian signs absorbed into the fifteen named monomial contributions, the ten cut reads are a binary incidence matrix T. Two different cuts share exactly two matchings: subdivide by the two cuts to get four parts of sizes 1,2,2,1; match only complementary two-bit parts. Consequently TTᵀ=4I+2J. It has rank ten over Q, and the centered cut modes all have the same squared gain four.

On any one cut, give its six crossing matchings the permutation signs of its 3×3 determinant instead of all ones. This yields a vector in ker T: on the same cut the signs sum to zero, and on a different cut the two surviving matchings differ by one transposition. The ten alternating vectors span the **entire saturated integer kernel**, of rank five. An exact Smith calculation below also gives the read map invariant factors

    1,1,1,1,1,2,2,2,2,4.

Thus all cut reads together still leave five rational degrees of freedom, and over any even modulus there are additional ambiguities. Over Z/m, each nonempty read fiber has m^5 gcd(m,2)^4 gcd(m,4) members. These statements concern an abstract ledger of fifteen independent contributions; they do not assert that arbitrary ambiguity vectors can be realized by changing entries of an analytic matrix. In particular this is not a replacement for Cao's residue-class minors or its contour certificate.

## Integer replay

```js

const V=[0,1,2,3,4,5],M=[];
function match(R,S){if(!R.length){M.push(S);return;}for(let j=1;j<R.length;j++)match(R.filter((_,i)=>i!==0&&i!==j),[...S,[R[0],R[j]]]);}
match(V,[]);
const cuts=[];for(let i=1;i<6;i++)for(let j=i+1;j<6;j++)cuts.push([0,i,j]);
const T=cuts.map(A=>M.map(P=>P.every(([i,j])=>A.includes(i)!==A.includes(j))?1:0));
const U=cuts.map((A,s)=>M.map((P,p)=>{
 if(!T[s][p])return 0;
 const B=A.map(i=>P.find(E=>E.includes(i)).find(j=>j!==i));let e=0;
 for(let j=0;j<B.length;j++)for(let k=j+1;k<B.length;k++)e+=B[j]>B[k];
 return e%2?-1:1;
}));
const detG=T.map(a=>T.map(b=>a.reduce((s,x,i)=>s+x*b[i],0)));
const orth=T.every(a=>U.every(b=>a.reduce((s,x,j)=>s+x*b[j],0)===0));
function snf(C){
 const A=C.map(c=>c.map(BigInt)),R=A.length,Q=A[0].length, vals=[];
 const abs=x=>x<0n?-x:x;
 for(let k=0;k<R&&k<Q;k++){
  let a=-1,b=-1;
  for(let i=k;i<R;i++)for(let j=k;j<Q;j++)if(A[i][j]&&(a<0||abs(A[i][j])<abs(A[a][b]))){a=i;b=j;}
  if(a<0)break;
  const row=i=>{[A[k],A[i]]=[A[i],A[k]];},col=j=>{for(let i=0;i<R;i++)[A[i][k],A[i][j]]=[A[i][j],A[i][k]];};
  row(a);col(b);
  while(true){
   let redo=false;
   for(let i=k+1;i<R;i++)if(A[i][k]){
    const t=A[i][k]/A[k][k];for(let j=k;j<Q;j++)A[i][j]-=t*A[k][j];
    if(A[i][k]){row(i);redo=true;break;}
   }
   if(redo)continue;
   for(let j=k+1;j<Q;j++)if(A[k][j]){
    const t=A[k][j]/A[k][k];for(let i=k;i<R;i++)A[i][j]-=t*A[i][k];
    if(A[k][j]){col(j);redo=true;break;}
   }
   if(redo)continue;
   let i0=-1;for(let i=k+1;i<R;i++)for(let j=k+1;j<Q;j++)if(A[i][j]%A[k][k])i0=i;
   if(i0<0)break;
   for(let j=k;j<Q;j++)A[k][j]+=A[i0][j];
  }
  vals.push(Number(abs(A[k][k])));
 }
 return vals;
}

if(!orth||detG.some((row,i)=>row.some((v,j)=>v!==(i===j?6:2)))||
 snf(T).join()!=="1,1,1,1,1,2,2,2,2,4"||snf(U).join()!=="1,1,1,1,1")
 throw Error("determinant dictionary");
```

The Smith procedure uses integral row and column Euclidean operations. Since the ten alternating rows have five invariant factors equal to one, their row lattice is saturated in Z^15. Orthogonality and rank then identify it with ker T over Z. This exact finite result is a reusable graph/determinant comparison; the number of knots in the outer contour check is a different certificate question.
