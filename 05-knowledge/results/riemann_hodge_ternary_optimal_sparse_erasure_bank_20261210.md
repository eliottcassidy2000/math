# An optimal 60-chart ternary Hodge bank corrects one error

2026-12-10. In the rank-ten ternary degree-18 detector model, [55 fixed charts suffice with no erasures](gauss_hodge_optimal_affine_selector_count_20261210.md); the complete projective bank gives much higher redundancy. For **at most one erased chart** the optimal small bank is **56**. For **at most two erased charts**, or **one corrupted chart at an unknown location**, the optimum is **60**. A cyclic pentagon makes the latter bank explicit, with no optimized search required to construct or certify it. These are minimal counts in the one-reading-per-chart model, not bounds on the number of valuations on an arbitrary surface.

## Evaluations and the lower bound

The split-line detector for \(v\in\mathbb F_3^{10}\setminus0\) pairs as \(v^2\) with the degree-18 class via the top truncated monomial. Because 2 is a unit, this is the full 55-dimensional quadratic evaluation model on \(\mathbb P^9(\mathbb F_3)\). Begin with the 55 line positions \(e_i,e_i+e_j\) for \(i<j\). The corresponding squares form a basis: subtracting the two diagonal squares isolates the mixed product.

A bank that keeps full rank after two erasures gives a linear \([n,55,\ge3]_3\) code. For \(h=n-55\), its parity-check columns must be nonzero and pairwise nonproportional (otherwise one vector of weight at most two is in the kernel), so
\[
                           n\le(3^h-1)/2.
\]
For \(h\le4\) the right side is at most 40, impossible. Thus \(n\ge60\), independently of the Veronese constraint. One erasure already forces \(n\ge56\) by dimension.

In the displayed basis of squares, the coefficient of \((e_i+e_j)^2\) for a new position \(v\) is \(v_i v_j\), and that of \(e_i^2\) is
\[
                          2v_i^2-v_i\sum_j v_j.
\]
For a 56th position take \(v=(1,\ldots,1)\): both kinds of coefficients are one in \(\mathbb F_3\). Its single relation has no zero coefficient, so any erasure leaves a basis.

## Five checks from the five labels of a pentagon

Group the ten coordinates into \((A_i,B_i)\) for \(i\in\mathbb Z/5\). Add five positions \(v_t\), labeled by \(t\in\mathbb Z/5\), with
\[
 (v_t(A_i),v_t(B_i))=
 \begin{cases}
  (0,0)&t=i,\\
  (1,1)&t=i\pm1,\\
  (1,-1)&t=i\pm2.
 \end{cases}
\]
Every row sums to one in \(\mathbb F_3\). Use its coordinate relation in the original basis as one parity check. The columns on the five new positions are the coordinate unit vectors up to overall signs.

Classify the other syndrome columns by their supports among the five checks.

* **Diagonals on \(B_i\):** support \(\{i-1,i+1\}\), five distinct pairs. This follows from \(2v^2-v\) with \(v\) the coordinate entry.
* **Diagonals on \(A_i\)** and **within-pair mixed coordinates \(A_iB_i\):** support the four labels other than \(i\). The diagonal is constant one there; the mixed column has both signs. Hence they are inequivalent even up to scalar.
* **Mixed coordinates between two different groups \(i,j\):** support the three labels outside \(\{i,j\}\). For that support, the four columns are the products from the two binary choices. Changing the choice in group \(i\) multiplies by its sign pattern on the other three checks. Its unique singleton sign, up to negation, lies at \(2i-j\pmod5\): the two sign-matched pairs of group \(i\) are precisely the reflection pairs around \(i\). Similarly for group \(j\) the singleton is at \(2j-i\). These are different, since \(3(i-j)\ne0\bmod5\). Thus the two sign patterns are distinct nontrivial elements of the two-dimensional binary group of sign patterns on three coordinates modulo global negation, and their four products give all four projective sign patterns.

Different support sizes separate these families from each other and from the unit columns on the new positions. Within a support all the specified columns are distinct even projectively. All 60 parity-check columns are therefore nonzero and pairwise nonproportional. For two erasures their two directions give a unique solution; for a single unknown corruption its nonzero syndrome identifies both the unique projective column and its error scalar. The five-label geometry is in the actual check matrix, not a comparison based on the numbers of charts alone.

The bank uses true projective positions; the five appended positions are distinct and have eight nonzero entries each, so none repeats an old basis line. Since the surviving detectors always span the degree-18 dual, the higher-degree spanning consequences of the [same chart model](gauss_hodge_optimal_affine_selector_count_20261210.md) apply after the same erasures, when those readings are included.

## Exact certificate

Construct the five positions from the pentagon formula, enumerate all 60 syndrome columns, and check projective injectivity (equivalently all 1,770 two-erasure pairs). Independently check the 56-chart one-erasure relation.

```js
const mod=x=>(x%3+3)%3;
const I=Array.from({length:5},(_,i)=>i),R=Array.from({length:10},(_,i)=>i);
const base=R.flatMap(i=>R.slice(i).map(j=>[i,j]));
function coord(v,i,j){return mod(i===j?2*v[i]**2-v[i]*v.reduce((s,x)=>s+x,0):v[i]*v[j]);}
function verify(V){
 const C=base.map(([i,j])=>V.map(v=>coord(v,i,j)));
 for(let j=0;j<V.length;j++)C.push(V.map((_,i)=>+(i===j)));
 if(V.length===1){if(C.some(v=>!v[0]))throw Error("zero");return [C.length,1];}
 const norm=v=>{const a=v.find(x=>x!==0);if(a===undefined)throw Error("zero");return v.map(x=>mod(x*a)).join("");};
 if(new Set(C.map(norm)).size!==C.length)throw Error("repeated direction");
 return [C.length,C.length*(C.length-1)/2];
}
const rows=I.map(t=>I.flatMap(i=>{
 const d=(t-i+5)%5;return d===0?[0,0]:[1,d===1||d===4?1:2];
}));
console.log(verify([R.map(()=>1)]),verify(rows));
```
