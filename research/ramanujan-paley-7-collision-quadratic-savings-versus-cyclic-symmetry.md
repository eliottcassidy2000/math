# Paley(7) cubic carry: quadratic-field savings cost cyclic symmetry

The [two-Fano-shore calculation](https://github.com/eliottcassidy2000/abstract-structures/blob/3db5ad7e803d832dc84e00f0b58d2431c1f1a786/abstract-concepts/paley-two-fano-shores-shared-witt-collision-quotient.md) needs a 12-dimensional common collision quotient over F₂. Over F₄ the exact optimum is **8**, but no eight-dimensional marked quotient there can respect cyclic translation of the seven labels. More generally, over F_(2^f), an eight-dimensional quotient retaining all 14 cyclic triples **and** respecting translation exists exactly when 3 divides f. So the first extension degree for the saving is two without translation, three with translation.

## A quadratic-field witness and exact incidence census

Use the square-zero box F₄[X,Y,Z]/(X²,Y²,Z²), with α²+α+1=0. The seven named linear forms, in order, have coefficient vectors
```
(1,0,0), (0,1,0), (0,1,1), (0,0,1), (1,1,1), (1,α,α+1), (1,α+1,α).
```
Every one of the 14 marked triples is an independent triple, checked below. One nonzero cubic injects its own eight-dimensional square-zero box, giving the lower bound even for filtered quotients. Every minimal quotient is represented on its three-dimensional cotangent space, because cubic survival only sees the three initial linear classes. Every pair occurs in a marked triple, so the seven projective points are distinct. For any seven distinct points of PG(2,4), each point lies on a collinear triple among them: there are six other points but only five lines through that point. Hence at least three collinear triples are necessary. The displayed witness has exactly three, all unmarked, so it keeps 32 of the 35 possible cubic products, the maximum possible at dimension eight over F₄.

Fix the marked triple (0,1,3) as the coordinate axes. There are 7,308 assignments in these normalized projective coordinates; 504, 4,158 and 2,646 have respectively 3, 4 and 5 collinear triples. Divide by nine for the diagonal stabilizer of the three axes. It acts freely: a nonscalar diagonal fixes at most a line and a point (six points), or just three eigenpoints, never seven distinct points. Thus the projective class counts are 56, 462, 294. This counts labelled projective realizations, not abstract unmarked quotient algebras or choices of higher coefficients.

## Why cyclic translation needs the cubic field

An equivariant eight-dimensional quotient induces a projective map of order seven on its cotangent labels: distinctness prevents the translation from acting trivially. If 3 does not divide f, then q=2^f has order three mod seven and gcd(q−1,7)=1. Hence a projective order-seven matrix lifts to a linear order-seven matrix by rescaling. Every nontrivial seventh root has minimal polynomial of degree three over F_q, so a nontrivial linear order-seven action on a three-dimensional vector space is irreducible. Identify it with multiplication by ζ of order seven in F_(q³). The projective orbit of any nonzero vector is, after multiplying by its inverse, the seven nonzero elements of the embedded F₈. Every binary line {u,v,u+v} is dependent over F_q, so this orbit contains a dependence Fano plane on the seven labels. The [binary Fano seam census](https://github.com/eliottcassidy2000/abstract-structures/blob/3db5ad7e803d832dc84e00f0b58d2431c1f1a786/abstract-concepts/paley-two-fano-shores-shared-witt-collision-quotient.md) says every labelled Fano plane meets the marked triples. This rules out equivariance.

If 3 divides f, choose ζ of order seven in F_q and use the seven vectors (1,ζ^i,ζ^(2i)). Every triple is independent by Vandermonde, and translation is implemented by the diagonal map with entries (1,ζ,ζ²). It therefore extends to the entire square-zero quotient, giving the exact symmetry-preserving construction. Over F₄ cyclic translation acts freely on the valid projective classes; any fixed class would supply precisely the forbidden lift. Thus the 812 classes split into 116 translation orbits.

## Replay and archive bridge

```js

const mul=(a,b)=>{let z=0;while(b){if(b&1)z^=a;b>>=1;a<<=1;if(a&4)a^=7;}return z;};
const V=[];
for(let x=0;x<4;x++)for(let y=0;y<4;y++)for(let z=0;z<4;z++)if(([x,y,z].find(Boolean))===1)V.push([x,y,z]);
const P=Array(7).fill(-1), basis=[0,1,3], rest=[2,4,5,6], M=[],U=[];
for(let z=0;z<3;z++)P[basis[z]]=V.findIndex(w=>w[z]===1&&w.reduce((a,b)=>a+b,0)===1);
const f=(i,j)=>[1,2,4].includes((j-i+7)%7);
for(let i=0;i<7;i++)for(let j=i+1;j<7;j++)for(let k=j+1;k<7;k++)
 (f(i,j)===f(j,k)&&f(j,k)===f(k,i)?M:U).push([i,j,k]);
const det=(a,b,c)=>mul(a[0],mul(b[1],c[2])^mul(b[2],c[1]))^mul(a[1],mul(b[0],c[2])^mul(b[2],c[0]))^mul(a[2],mul(b[0],c[1])^mul(b[1],c[0]));
const hist={}, witness={};let N=0;
function dfs(i,mask){
 if(i===rest.length){
  N++;
  const n=U.filter(A=>!det(...A.map(j=>V[P[j]]))).length;
  hist[n]=(hist[n]||0)+1;
  witness[n]??=P.map(j=>V[j]);return;
 }
 const j=rest[i];
 for(let v=0;v<V.length;v++)if(!(mask>>v&1)){
  P[j]=v;
  if(M.every(A=>A.some(k=>P[k]<0)||det(...A.map(k=>V[P[k]]))))dfs(i+1,mask|(1<<v));
  P[j]=-1;
 }
}
dfs(0,P.filter(x=>x>=0).reduce((s,j)=>s|(1<<j),0));

if(N!==7308||JSON.stringify(hist)!=='{"3":504,"4":4158,"5":2646}')throw Error("census");
```

The [older first-42 flat torus](https://github.com/eliottcassidy2000/math/blob/bfabba66c8cb5d43c2741370985de5245307d173/research/first-42-three-flat-tiling-quotients-and-Paley-flags.md) names the two Fano shores as the two elementary face families. The quadratic field lets those families share one box but not the original translation; the cubic field allows both. The bridge keeps the actual triple dependencies and the named cyclic action, not a coincidence of the dimensions 8 and 12. This is a finite collision quotient, not an extracted Lean witness.

## Exact equivariant dimension over the nonsplitting fields: fourteen

The eight-dimensional obstruction can be sharpened. When 3 does not divide f, the minimum *translation-equivariant* dimension is **14**, even over F₂ where the unrestricted minimum is 12.

For the upper bound take V=K⊕F_(q³) with translation acting as 1⊕multiplication by ζ. Give the seven labels v_i=(1,ζ^i). Form the square-zero exterior algebra on V in characteristic two, kill degrees ≥4 and kill the one-dimensional cubic volume of the three-dimensional nontrivial summand U. The dimension is 1+4+6+3=14. The degree-three read is the affine triangle in Λ²U, via (ζ^j−ζ^i)∧(ζ^k−ζ^i). The two differences are distinct and nonzero in F₈, hence independent over F₂ and also over K: dependence would force their ratio into F₈∩K=F₂. Thus the quotient retains all 35 triples, and the given vectors generate V because no nontrivial linear character of U can be constant on all seven points (their sum in U is zero, and they span U).

For the lower bound assume the quotient has dimension <14. Then J⁴=0 since a surviving quartic alone injects a 16-dimensional box. Write V=J/J², E=J²/J³, W=J³. All are cyclic-translation representations and V is generated by the orbit of the first label. The irreducible dimensions of the seven-cycle are 1,3,3, so dim V is 3,4,6 or 7 (smaller cannot hold a surviving triple). For every scalar cubic form in W* its contractions land in E*, as in the cited binary lower bound; a nonzero decomposable form has contraction rank three, and rank four is impossible. In particular dim W≥2 implies dim E≥4: if dim E≤3 all scalar forms would have rank three with the same contraction space, which determines the same three-dimensional support and hence the same one-dimensional space of volume forms.

* At dim V=3 no surviving cubic chart can fit the two Fano shores.
* At dim V=4, V=1⊕U. In Λ³V* the invariant subspace is the single volume on U and cannot read all marked triples. Thus W* contains the other irreducible summand, of dimension three, consisting of θ∧Λ²U* where θ spans the trivial axis. Contracting these forms gives all of Λ²V*, so dim E≥6 and the total is at least 14.
* At dim V=6, if W has dimension ≥2 it either has a nontrivial three-dimensional summand (then 1+6+4+3≥14) or is entirely trivial. The invariant scalar cubic forms are exactly the volumes on the two irreducible summands: over the closure the only distinct weight triples from {1,2,3,4,5,6} summing to zero mod seven are {1,2,4} and {3,5,6}. No single volume reads all marked triples. If the reads are solely invariant they must involve both, so contraction space has dimension six (this also holds for a single invariant sum with both coefficients nonzero). With any nonzero W this gives 14.
* At dim V=7, if dim W≥2 use 1+7+4+2=14. Otherwise its scalar form is invariant. A rank-three form would be a volume on a three-dimensional invariant quotient, necessarily one of the irreducible three-dimensional modules, and again fails a marked triple. The contraction rank is therefore at least five, giving 1+7+5+1=14.

Thus the unrestricted versus equivariant budgets are 12 versus 14 over F₂, and 8 versus 14 over F₄. Over any field with cubic extension degree in the coefficient field, the 8-dimensional equivariant Vandermonde witness instead attains the absolute minimum.
