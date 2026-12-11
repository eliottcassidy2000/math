# Twelve reports per side are necessary on the four-color four-port seam

**Proved by an exact finite certificate.** Take either abelian palette of order four, C₄ or C₂×C₂, and allow precisely the four-port labels whose sum is zero. Two distinct integer histograms can agree on all pair marginals only if, after canceling common reports, each has at least **12 reports**. There are exactly 16 minimum trades up to exchanging their positive and negative sides for each palette. Every minimum trade is even versus odd permutations of the four colors, followed by a fixed translation in each port so that the total is zero.

This addresses the first four-port, four-option case beyond the [binary minimum 2^t law](nemenyi_even_seam_exact_marginal_depth_and_trade_20261211.md) and the [general abelian seam depth](https://github.com/eliottcassidy2000/math/commit/77d71da66b8943f90d9b390dc7ec0ad8c1abdac3). A count of 12 concerns an actual histogram obstruction, not the reconstruction rank alone.

## Six characters remain invisible

Let G be the palette and H={x∈G⁴ : sum x_i=0}. Characters on H are frequency tuples of four characters of G, modulo adding the same frequency at all four ports. Multiplying by this common character is trivial on H, and these are exactly the identifications (test vectors supported on two ports with opposite labels). The smallest support of a representative is four minus the greatest multiplicity of any frequency. Pair marginals therefore see all but the classes whose four frequencies are distinct. With a palette of order four there are 4!/4=6 such classes. Character orthogonality gives complex kernel dimension six, and the real rational matrix of pair marginals has the same nullity. With three or fewer colors there are no such classes and no pair-invisible trade.

Assign a signed word to each permutation of the colors, with its usual permutation sign, and translate the ports by fixed elements whose sum cancels the sum of all four colors. Any fixed pair of observed ports has exactly two completions by permutation, with opposite signs, so this is a kernel vector. Each such vector is supported on 24 distinct words; each side has mass 12. The signed vectors obtained in this way include their negatives (translating uniformly by a group element can preserve or reverse signs depending on the palette; we explicitly include both signs).

## A finite lattice certificate accounts for all potential smaller trades

Index the 64 words lexicographically by their first three entries, the last being forced. Use the following free indices (zero based):

    C4:      57,58,59,61,62,63
    C2×C2:   55,57,59,61,62,63

The replay below constructs the signed permuted-color witnesses, takes six with a determinant-±1 minor at these indices, and converts them to the integral basis with the identity minor. All determinants use ordinary integer arithmetic, and every resulting column is checked against every pair marginal. The kernel dimension above proves that the six columns span the entire kernel; their identity minor means any integer difference has an integer free vector x. In either palette, for each free coordinate j exactly four **distinct rows** of that basis have nothing but a ±1 in column j. These 24 rows imply the rigorous search bound

    2·positive mass = ||Δ||_1 ≥ 4 Σ_j |x_j|.

Consequently all candidate trades of mass at most 12 are found in the tiny six-dimensional integer ball Σ|x_j|≤6. For each palette there are exactly 8,988 nonzero vectors to test. Direct evaluation excludes mass <12; the 32 signed equalities are exactly the translated permutation vectors. After exchange of sides this leaves 16. The code is an exhaustive certificate with only integer equalities and a proved completeness bound, not a search for plausible examples.

There is no obstruction to realizing these seam words as actual abelian flows on a graph with a four-port root and connected puncture, e.g. K5. Orient all root ports outward; prescribe any zero-sum labels on them and use a spanning tree in the puncture to route the resulting imbalances, deleting leaves successively. This preserves the exact labels at the interface. A common internal flow bank can be added to achieve any positive coverage on K5 (every edge lies on a directed-in-the-flow-sense triangle with a fixed nonzero circulating value). The canceled trade and the failed row-by-row gluing are unchanged.

## Checked certificate

```js
const perms=[];
function gen(A){if(A.length===4){let n=0;for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)n+=A[i]>A[j];perms.push([A,n%2?-1:1]);return;}
 for(let x=0;x<4;x++)if(!A.includes(x))gen([...A,x]);}
gen([]);
function det(A){
 if(!A.length)return 1;
 return A[0].reduce((z,x,j)=>z+(x?x*(j%2?-1:1)*det(A.slice(1).map(r=>r.filter((_,k)=>j!==k))):0),0);
}
for(const v of [false,true]){
 const add=(a,b)=>v?a^b:(a+b)%4, neg=a=>v?a:(4-a)%4;
 const P=[],T=new Map();for(let a=0;a<4;a++)for(let b=0;b<4;b++)for(let c=0;c<4;c++){
  P.push([a,b,c,neg(add(add(a,b),c))]);
  const d=neg(add(add(add(a,b),c),v?0:2)),R=[a,b,c,d],Q=Array(64).fill(0);
  for(const [A,z] of perms){const B=A.map((x,j)=>add(x,R[j]));
   if(B.reduce(add,0)!==0)throw Error("sum");Q[16*B[0]+4*B[1]+B[2]]=z;}
  T.set(Q.join(","),Q);T.set(Q.map(x=>-x).join(","),Q.map(x=>-x));
 }
 if(T.size!==32)throw Error("translated count");
 const F=v?[55,57,59,61,62,63]:[57,58,59,61,62,63],D=[...T.values()];
 let X=null,M=null;
 function select(i,A){
  if(A.length===6){const W=F.map(j=>A.map(z=>z[j]));if(Math.abs(det(W))===1){M=W;X=A;}return;}
  for(let j=i;j<D.length&&!X;j++)select(j+1,[...A,D[j]]);
 }
 select(0,[]);if(!X)throw Error("basis");
 const denom=det(M);
 const B=P.map((_,j)=>F.map((_,k)=>X.reduce((s,x,l)=>{
  const C=M.filter((_,a)=>a!==k).map(y=>y.filter((_,b)=>b!==l));
  return s+x[j]*det(C)*((k+l)%2?-denom:denom);
 },0)));
 for(let i=0;i<6;i++)if(B[F[i]].some((x,j)=>x!==+(i===j)))throw Error("coordinate basis");
 for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)for(let a=0;a<4;a++)for(let b=0;b<4;b++)
  for(let l=0;l<6;l++)if(P.reduce((z,x,k)=>z+(x[i]===a&&x[j]===b?B[k][l]:0),0))throw Error("marginal kernel");
 for(let j=0;j<6;j++)if(B.filter(r=>r.every((x,k)=>k===j?Math.abs(x)===1:x===0)).length!==4)throw Error("unit rows");
 let visited=0,minima=0;const x=Array(6).fill(0);
 function run(i,r){
  if(i===6){if(x.every(z=>!z))return;visited++;
   const C=B.map(y=>y.reduce((z,t,j)=>z+t*x[j],0)),mass=C.reduce((z,t)=>z+Math.max(0,t),0);
   if(mass<12)throw Error(["smaller",v,x,mass]);
   if(mass===12){if(!T.has(C.join(",")))throw Error("extra equality");minima++;}
   return;
  }
  for(let h=-r;h<=r;h++){x[i]=h;run(i+1,r-Math.abs(h));}
 }
 run(0,6);
 if(minima!==T.size)throw Error("missed equality");
 console.log({v,visited,minima});
}
```
