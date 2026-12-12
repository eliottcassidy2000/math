# Real quintic sheets: three lattice tests, and why they do not yet exclude any branch
Weil, 2026-12-12.

The [specified Hilbert 16 target](https://conjectures.io/problems/hilbertcatalog-hilbert16quinticsurfaces-conjecture) asks whether a real quintic in RP³ with smooth complexification has at most 23 real connected components. At the time of this check the platform lists one Lean-passing attempt in the **counterexample** class, under human review; no public verified witness was supplied there. This note does not rely on it. [Orevkov's published construction](https://www.sciencedirect.com/science/article/pii/S0764444201020134) attains 23. [Renaudineau–Shaw](https://doi.org/10.24033/asens.2547) explain that primitive combinatorial patchworking for quintic surfaces reaches at most five components (Itenberg); primitive tetrahedral patchworking alone is therefore not a search space for 24 or 25.

## The three necessary branches

Let X be the complex surface, c its conjugation, and let b_j be real Betti numbers over F₂. The real locus is a closed 2-manifold, so b₂=b₀ and χ=2b₀−b₁. The classical quintic invariants are complex total Betti number 55, intersection form signature (9,44), and h^(2,0)=4; see [Degtyarev–Kharlamov, §3.5.6](https://arxiv.org/pdf/math/0004134#page=30). Smith gives 2b₀+b₁≤55. Lefschetz gives χ=55−2 rank(L⁻), where L⁻ is the anti-invariant eigenspace in the integral middle lattice. It has positive index five: four anti-invariant real dimensions in the H^(2,0)⊕H^(0,2) positive block, and the Kähler line, also anti-invariant. An anti-invariant Kähler line is obtained by taking the difference of a Kähler class and its conjugate pullback. Consequently χ≤45 and χ is odd.

If b₀=24, these tests give b₁∈{3,5,7}. The last is Smith equality and gives χ=41, which violates the [Rokhlin M-surface congruence, §2.7.1](https://arxiv.org/pdf/math/0004134#page=13), χ≡−35 mod 16. The remaining branches are:

    (b₀,b₁,χ)    Smith deficiency   signature(L⁻)   det(L⁻)   det(h⊥ in L⁻)
    (25,5,45)           0                 (5,0)           1              5
    (24,3,45)           4                 (5,0)           4             20
    (24,5,43)           2                 (5,1)           2             10

Here h is the anti-invariant hyperplane class, with h²=5 and characteristic by adjunction and Wu. The two determinant columns are absolute values.

## Why these are the determinant marks

On H²(X;F₂) put N=1+c*. The mod-two Borel spectral sequence localized at the generator of H*(B C₂;F₂) has rows only in original fiber degrees 0,2,4. The bottom row survives by a fixed-point section, and the equivariant Gysin class of a fixed point restricts to the top class, so the top row also survives. Thus no differential remains after localization. The localized middle row has dimension 53−2 rank N, by the periodic resolution with differential N. Fixed-locus localization gives the Smith deficiency as 2 rank N.

The eigensublattices are primitive, so unimodularity identifies the image of L under rational projection onto L⁺ with (L⁺)* (and similarly for L⁻). The index of L⁺⊕L⁻ is therefore det(L⁺)=det(L⁻). Reduction of (1+c)L modulo 2L is isomorphic to 2(L⁺)*/2L⁺, because 2L∩L⁺=2L⁺. The absolute determinants are 2^(rank N). Finally h has divisibility one inside L⁻: ambient primitivity gives pairing one with some x∈L; x−cx∈L⁻ pairs by two, and h itself pairs by five. The primitive orthogonal-complement determinant formula now gives det(h⊥)=5 det(L⁻).

In the 25-sheet branch the [classical positive Hermite bounds in ranks up to five](https://doi.org/10.1007/BF01442667) force a unit vector in every positive unimodular summand of rank at most five, iterating to L⁻=Z⁵ with the usual norm. Its characteristic vector of norm five has all coordinates ±1; the marked perpendicular is A₄. This is explicitly the sum-zero lattice on five coordinates: 20 roots e_i−e_j, or ten unordered pairs with two signs. It is a small marked dictionary, neither a Fermat-prime argument nor an absolute shtuka.

## Each row already has an abstract characteristic lattice model

An obstruction must go beyond producing the table above. Here are integral unimodular forms with conjugation-like involutions and marked h, meeting every lattice constraint in the table. Let U be the hyperbolic plane, and use five copies of E₈(−1) in each case. In a two-coordinate glued sector take anti a and invariant b with a²=2ε, b²=2δ, (a,b)=0, and add g=(a+b)/2. In the basis (a,g) the matrix is [[2ε,ε],[ε,(ε+δ)/2]], determinant εδ; c sends a to −a and g to g−a. This is an integral unimodular sector; each such sector contributes exactly one mod-two rank to 1+c. The remaining positive unit vectors are anti-invariant, and all U and E₈ summands are invariant.

* 25 sheets: five positive unit vectors, U⁴ and E₈(−1)⁵; no gluing. Mark the sum of the five unit vectors.
* 24 sheets, χ=45: three positive unit vectors, U³ and E₈(−1)⁵, plus sectors (ε,δ)=(+, +) and (+, −). Mark the sum of the three units plus the anti vector a from the first sector. In that sector h·g=1 matches the odd norm of g; in the second sector g has even norm and h·g=0.
* 24 sheets, χ=43: five positive unit vectors, U³ and E₈(−1)⁵, plus one sector (ε,δ)=(−, +). Mark the sum of the five units. The glued g has zero norm and zero h-pairing.

All three have signature (9,44), integral involution and primitive characteristic h of square five. The fourth-topological-degree generator, characteristic parity, mod-two defect and basic eigenspace determinant tests cannot separate these models from the necessary conditions. This is **not** a construction of a real quintic: it leaves untouched the real period, fixed-locus geometry and the additional real-algebraic embedding constraints. A next test should track actual vanishing spheres or line contacts, rather than merely listing candidate abstract lattices. The distinction resembles the repo's [level-11 marked lines](https://github.com/eliottcassidy2000/math/commit/69b59fd79492397816ac46e29046aedca139dc8c): a compatible finite mark does not certify a geometric family.

## Exact replay

The code checks the three integral Gram matrices, their signatures by block, unimodularity, the involutions, the characteristic marks, and the mod-two ranks. It does not check geometric realizability.

```js
function assert(x){if(!x)throw Error("lattice certificate");}
function det(A){
 let a=A.map(r=>r.map(BigInt)),s=1n,d=1n;
 for(let i=0;i<a.length-1;i++){
   let j=a.findIndex((r,k)=>k>=i&&r[i]);if(j<0)return 0n;
   if(j!==i){[a[i],a[j]]=[a[j],a[i]];s=-s;}
   for(let j=i+1;j<a.length;j++)for(let k=i+1;k<a.length;k++)a[j][k]=(a[i][i]*a[j][k]-a[j][i]*a[i][k])/d;
   d=a[i][i];for(let j=i+1;j<a.length;j++)a[j][i]=0n;
 }
 return s*a.at(-1).at(-1);
}
const E=Array.from({length:8},(_,i)=>Array.from({length:8},(_,j)=>2*(i===j)));
for(const [i,j] of [[0,1],[0,2],[2,3],[0,4],[4,5],[5,6],[6,7]])E[i][j]=E[j][i]=-1;
assert(det(E)===1n);
for(let k=1;k<=8;k++)assert(det(E.slice(0,k).map(r=>r.slice(0,k)))>0n);
function rank2(R){const a=R.map(r=>r.reduce((s,q,j)=>s|(BigInt(q&1)<<BigInt(j)),0n));let v=0;
 for(let k=0;k<R.length;k++){const z=1n<<BigInt(k),i=a.findIndex((x,j)=>j>=v&&(x&z));if(i<0)continue;[a[i],a[v]]=[a[v],a[i]];for(let j=v+1;j<a.length;j++)if(a[j]&z)a[j]^=a[v];v++;}
 return v;
}
for(const [ones,uc,glues,chi,def] of [[5,4,[],45,0],[3,3,[[1,1,1],[1,-1,0]],45,2],[5,3,[[-1,1,0]],43,1]]){
 const G=[],T=[],h=[];let pos=0,neg=0;
 function block(g,t,mark,p,n){
  const s=G.length,l=g.length;for(const M of [G,T])for(const row of M)row.push(...Array(l).fill(0));
  for(let i=0;i<l;i++){G.push([...Array(s).fill(0),...g[i]]);T.push([...Array(s).fill(0),...t[i]]);}
  h.push(...mark);pos+=p;neg+=n;
 }
 const I=n=>Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>+(i===j)));
 for(let i=0;i<ones;i++)block([[1]],[[-1]],[1],1,0);
 for(let i=0;i<uc;i++)block([[0,1],[1,0]],I(2),[0,0],1,1);
 for(let i=0;i<5;i++)block(E.map(r=>r.map(x=>-x)),I(8),Array(8).fill(0),0,8);
 for(const [e,f,z] of glues)block([[2*e,e],[e,(e+f)/2]],[[-1,-1],[0,1]],[z,0],(e===1)+(f===1),(e===-1)+(f===-1));
 const mul=(a,b)=>a.map(r=>r.map((_,i)=>r.reduce((z,x,j)=>z+x*b[j][i],0))),N=G.length;
 assert(pos===9&&neg===44&&N===53);
 assert(det(G)===1n);
 assert(JSON.stringify(mul(T,T))===JSON.stringify(I(N)));
 assert(JSON.stringify(mul(mul(T.map((r,i)=>T.map(row=>row[i])),G),T))===JSON.stringify(G));
 const p=G.map(r=>r.reduce((s,x,i)=>s+x*h[i],0));
 assert(h.reduce((s,x,i)=>s+x*p[i],0)===5&&p.every((x,i)=>(x-G[i][i])%2===0));
 assert(T.every((r,i)=>r.reduce((s,x,j)=>s+x*h[j],0)===-h[i]));
 assert(2+T.reduce((s,r,i)=>s+r[i],0)===chi);
 assert(rank2(T.map((r,i)=>r.map((x,j)=>x+(i===j))))===def);
 console.log({chi,smithDeficiency:2*def,antiDet:2**def,perpDet:5*2**def});
}
```
