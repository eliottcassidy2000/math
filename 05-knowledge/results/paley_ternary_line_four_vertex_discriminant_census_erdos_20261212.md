# Paley boards: line-conditioned four-vertex discriminants

**PROVED** for every Paley tournament of order q=3^f with f odd, and for the stated four-type census in doubly regular tournaments. The 27-vertex check below is finite and exhaustive. This follows [the out-Laplacian 4/27 dictionary](seam_staircase64_tournament_cubic27_catalan_erdos_20261212.md) and [the affine-line root-triple observation](littlewood_seam_64_tilings_catalan_cubic_paley_4_27_20261212.md), but keeps two markings separate: containing an affine line versus being fixed by Frobenius.

## The four exit counts around a cyclic triangle

In a doubly regular tournament of order q=4λ+3, each vertex has 2λ+1 out-neighbors and each two vertices have λ common out-neighbors and λ common in-neighbors. Fix a cyclic triangle C. For j=0,1,2,3, write n_j for the number of outside vertices with exactly j arrows to C. Count vertices, arrows toward C, and pairs of those arrows. The resulting equations are

    Σ n_j = 4λ,        Σ j n_j = 6λ,        n_2+3n_3 = 3λ.

Each vertex of C has one in-neighbor inside, and each pair of vertices in C has no common in-neighbor inside; those are the two subtractions. Therefore, if s=n_3−n_0 is sources minus sinks, the vector is

    (n_0,n_1,n_2,n_3) = ((λ−s)/2, 3(λ+s)/2, 3(λ−s)/2, (λ+s)/2).

For a Paley tournament and C={a,b,c}, let f_C(x)=(x−a)(x−b)(x−c). The product of the three quadratic character tests for arrows x→C is +1 for j=1 or 3 and −1 for j=0 or 2. It is also −χ(f_C(x)), since χ(−1)=−1. The roots make zero contributions. Thus the elliptic trace of y²=f_C(x) is **4s**, not s: the full outside census includes mixed attachments, and their imbalance is three times the uniform-attachment imbalance. This differs from the earlier [fixed-field source/sink elliptic trace](ramanujan_catalan_seam64_tiling_symmetry_frobenius4_in27_20261212.md), which counts only scalar source/sink marks external to an irreducible root triangle in an extension board.

## Affine-line marking without Frobenius invariance

Take q=3^f with f odd and q≥27. Every affine F₃-line consists of a, a+d, a−d. Its three forward differences in that order are all d; one of d,−d is a square, so the line is cyclic. The involution x↦2a−x reverses all Paley arcs and preserves the line, giving s=0 exactly. Hence each line has n_0=n_3=λ/2 and n_1=n_2=3λ/2. The latter two types produce strongly connected four-sets: each mixed outside vertex can reach all of C and be reached from it. Two affine lines meet in at most one point, so a four-set contains at most one line.

There are q(q−1)/6 lines. To count all four-sets by tournament type, note that each out-neighborhood is a regular tournament on 2λ+1 vertices with outdegree λ. It has (2λ+1)·binom(λ,2) transitive triples, counted by source, and (2λ+1)λ(λ+1)/6 cyclic triples, by subtraction. Multiply by q for transitive four-sets or for source plus cyclic triple; the sink version has the same count. Subtract all three types from binom(q,4) to get q(2λ+1)λ(λ+1)/2 strong four-sets. In the out-Laplacian classification this yields:

| Four-vertex type | Depressed discriminant | Fraction containing an affine F₃-line | Count with line at q=27 |
|---|---:|---:|---:|
| Transitive | +4 | 0 | 0 |
| Source and cycle | −27 | 1/(λ+1) | 351 |
| Sink and cycle | −27 | 1/(λ+1) | 351 |
| Strong | −4 | 2/(λ+1) | 2,106 |

In particular 2,808 out of 17,550 four-sets on the 27-board carry an affine line; the marked property favors strong tournaments over either source/sink type by a factor of two within their respective classes. It does not force discriminant −27.

For completeness, the doubly regular identity for Paley uses the common-neighbor character sum. For a≠b, on z outside {a,b}, the sum of χ(z−a)+χ(z−b) is zero since χ(−1)=−1; the sum of χ((z−a)(z−b)) is −1 by the bijection (z−a)/(z−b) to the field with 0,1 omitted. Expanding the two square indicators then gives (q−3)/4 common out-neighbors; reversal gives common in-neighbors.

## Which of the Frobenius marks also contain a line?

At q=27, a Frobenius-invariant four-set consists of a scalar c∈F₃ and one nonfixed orbit of length three. All such four-sets have −27 by the earlier result. They contain an affine line exactly when that orbit has trace zero: an affine line has sum zero, and three named distinct points summing to zero necessarily form an affine F₃-line. A line in a four-set is unique, so Frobenius must preserve it; it can only be the length-three orbit. The trace is a nonzero linear map to F₃ (its polynomial x+x³+x⁹ cannot vanish on all 27 elements), so its kernel has nine points, six outside F₃, giving exactly two such orbits. The map x↦−x reverses the arrows and preserves the combined mark. Thus the two markings intersect in **six four-sets, three source and three sink**. The peer four-vertex root constructions from x³−x±1 are exactly the two underlying trace-zero triples: those are the only irreducible depressed cubics over F₃, because x³ is x on the scalars.

This is a concrete quotient boundary: four-vertex out-Laplacian discriminant, affine-line marking, and Frobenius-invariance preserve different parts of the 27-board information. None is a claim of an absolute shtuka or a new proof of Catalan or #151.

## Literal F₂₇ replay

```js
const X=n=>Array.from({length:n},(_,i)=>i);
const check=(x,s)=>{if(!x)throw Error(s);},m=x=>(x%3+3)%3;
const coeff=x=>[x%3,Math.floor(x/3)%3,Math.floor(x/9)];
const enc=a=>m(a[0])+3*m(a[1])+9*m(a[2]);
const dif=(x,y)=>enc(coeff(x).map((a,j)=>a-coeff(y)[j]));
function mul(x,y){
 const a=coeff(x),b=coeff(y),c=[0,0,0,0,0];
 for(let i=0;i<3;i++)for(let j=0;j<3;j++)c[i+j]+=a[i]*b[j];
 for(let i=4;i>=3;i--){c[i-2]+=c[i];c[i-3]+=c[i];}
 return enc(c);
}
const V=X(27),sq=new Set(V.slice(1).map(v=>mul(v,v))),e=(x,y)=>+(sq.has(dif(y,x)));
check(sq.size===13&&V.every(a=>V.every(b=>a===b||e(a,b)+e(b,a)===1)),"Paley signs");
const d=V.map(a=>V.reduce((z,b)=>z+e(a,b),0));
check(d.every(x=>x===13),"degree");
check(V.every(a=>V.every(b=>a===b||V.filter(v=>e(a,v)&&e(b,v)).length===6)),"common out");

const add=(x,y)=>dif(x,dif(0,y)),neg=x=>dif(0,x),F=x=>mul(mul(x,x),x);
const key=A=>A.slice().sort((x,y)=>x-y).join(",");
const lines=new Map();
for(const a of V)for(const d of V.slice(1)){
 const L=[a,add(a,d),add(a,neg(d))];lines.set(key(L),L);
}
check(lines.size===117,"line count");
const counts=[0,0,0,0],marked=new Set();
for(const L of lines.values()){
 const [a,b,c]=L,s=e(a,b)+e(b,c)+e(c,a);check(s===0||s===3,"cyclic line");
 const bins=[0,0,0,0];
 for(const v of V)if(!L.includes(v)){
  const j=L.reduce((t,a)=>t+e(v,a),0);bins[j]++;counts[j]++;
  const k=key([...L,v]);check(!marked.has(k),"unique affine line");marked.add(k);
 }
 check(bins.join()==="3,9,9,3","external arcs");
}
const stable=[0,0,0,0],joint=[0,0,0,0],all=[0,0,0,0];
for(let a=0;a<27;a++)for(let b=a+1;b<27;b++)for(let c=b+1;c<27;c++)for(let d=c+1;d<27;d++){
 const S=[a,b,c,d],k=["0123","1113","0222","1122"].indexOf(S.map(v=>S.reduce((t,u)=>t+e(v,u),0)).sort().join(""));
 check(k>=0,"score");
 all[k]++;
 if(S.every(v=>S.includes(F(v)))){stable[k]++;if(marked.has(key(S)))joint[k]++;}
}
check(counts.join()==="351,1053,1053,351"&&stable.join()==="0,12,12,0"&&joint.join()==="0,3,3,0"&&all.join()==="5265,2457,2457,7371","census");
console.log({lines:lines.size,counts,marked:marked.size,stable,joint,all});
```
