# Exact erasure thresholds for ternary integer-input hyperplane cuffs

**Proved for every quotient dimension \(d\ge3\).** Starting with all projective normal lines, the ordinary-integer ternary hyperplane bank first fails after \(3^{d-1}\) erasures. If the surviving normals must still span, the first failure instead takes \(10\cdot 3^{d-3}\) erasures. The two equality cases are a flat and a union of three flats, respectively. This is an exact robustness result for the finite Fourier comparison, not a claim about arithmetic heights or optimal small banks.

Use the [cubic-gradient criterion](https://github.com/eliottcassidy2000/math/commit/9bbe97fe7d6f0cc8506d715b3d6e53134c230594) for ordinary \(3\)-adic inputs and normalized cyclotomic Fourier reads on hyperplane cuffs. It says a bank of normals fails exactly when some nonzero cubic class \(P\) modulo the span of pure cubes has zero gradient at every chosen normal. The proof below counts **gradient zeros**, without assuming the value of \(P\) itself vanishes there; the value is not invariant modulo cubes.

## 1. All critical normals

Let \(Z(P)=\{v\in\mathbb F_3^d:\nabla P(v)=0\}\), including the zero vector. Its projective directions are the possible surviving normal lines in a failure witnessed by \(P\).

If \(Z(P)\) does not span, its size is at most \(3^{d-1}\). Equality forces it to be a full hyperplane, say \(x_d=0\). Write \(P=A(w)+x_d B(w)+x_d^2 C(w)+a x_d^3\). Vanishing on that hyperplane gives \(\nabla A=0,\ B=0\), as polynomials: both have degree at most two, so testing them over \(\mathbb F_3\) is injective. Thus up to pure cubes \(P=x_d^2 C\) with \(C\) a linear form in \(w\). If \(C\ne0\), its gradient in the \(w\) coordinates cannot vanish with \(x_d\ne0\), so the critical set is exactly the hyperplane. Its full space of cubic witnesses has dimension \(d-1\).

If \(Z(P)\) spans, choose a basis from it and use the corresponding coordinates. The gradients at the coordinate vectors kill all repeated-index terms \(x_i^2x_j\) with \(i\ne j\). Up to cubes \(P\) is therefore squarefree. Pick a nonzero monomial, name its variables \(x,y,z\), and scale its coefficient to 1. With the remaining coordinates \(w\) fixed, the three partial gradients in \(x,y,z\) come from
\[
 xyz+b_{xy}(w)xy+b_{xz}(w)xz+b_{yz}(w)yz+
              b_x(w)x+b_y(w)y+b_z(w)z+D(w).
\]
Translate \(x,y,z\) by linear forms in \(w\) to absorb the three quadratic cross coefficients. For this fixed \(w\) the necessary equations become
\[
   yz=\alpha(w),\qquad xz=\beta(w),\qquad xy=\gamma(w).
\]
If the right side is zero, the solutions are the three coordinate axes, giving seven vectors including zero. Otherwise at least one product is nonzero; its two factors have at most two choices over \(\mathbb F_3\), and the other product equations then determine the third factor or rule the choice out. Therefore
\[
  |Z(P)|\le 7\cdot 3^{d-3}
\]
in the spanning case, strictly below the hyperplane bound.

## 2. Equality in the spanning case retains one missing cubic direction

If all \(7\cdot3^{d-3}\) vectors are critical, every \(w\)-slice has seven solutions. In the translated cubic this forces the three linear-in-\((x,y,z)\) coefficients to vanish for every \(w\), and hence as quadratic polynomials. The cubic in the translated coordinates is \(xyz+D(w)\) modulo cubes. At \(x=y=z=0\) for every \(w\), the remaining gradient equations give \(\nabla D=0\), so \(D\) is a sum of cubes. The translations used here are linear changes in the full \((x,y,z,w)\) coordinate space and preserve the simultaneous gradient test.

Conversely \(P=L_1L_2L_3\) for independent linear forms gives equality. Its critical set is the union of the three pairwise intersections of their kernels; in quotient dimension three this is literally three coordinate axes. The critical vectors span. The three components are determined by the set: modulo their common intersection, no linear space inside the union can contain two different axes. Taking pairwise sums of the maximal components recovers the three factor hyperplanes. Thus all equality witnesses for the *same* spanning bank differ by a nonzero scalar modulo pure cubes. The missed cubic subspace has dimension one over \(\mathbb F_3\).

## 3. Sharp erasure counts

There are \((3^d-1)/2\) projective normal lines. Subtract the maximum surviving failing bank size in the relevant class:

| Requirement on the surviving normals | Largest failure | Fewest erasures causing failure |
|---|---:|---:|
| None | \((3^{d-1}-1)/2\) | \(3^{d-1}\) |
| Still span the full space | \((7\cdot3^{d-3}-1)/2\) | \(10\cdot3^{d-3}\) |

At first failure the banks are exactly the full critical sets of the indicated extremizers. For example in \(d=3\), any five distinct normals work, and so do any four that span. In \(d=4\) a full hyperplane leaves 13 possible surviving normals, whereas the largest spanning failure has only 10. These are worst-case erasure counts from the complete projective bank; they do not replace the smaller minimum number of well-chosen cuffs.

### Geometric prime-power corollary

The gradient-zero calculation also works over \(\mathbb F_q\) for \(q=3^a\), \(a\ge1\). The all-zero right-hand side of the three-product system gives \(3q-2\) vectors (three axes), while any nonzero right-hand side gives at most \(q-1\). Thus the two extremal affine counts are \(q^{d-1}\) and \((3q-2)q^{d-3}\), with the same equality configurations. In the abstract projective gradient-sampling problem the first erasures are \(q^{d-1}\) and \((q-1)(q+2)q^{d-3}\), respectively. This does not identify a Fourier cuff criterion over a new coefficient ring.

## 4. Finite replay

Enumerate every nonzero cubic class for \(d=3\) and all nonzero squarefree cubics for \(d=4,5\). The latter are a spanning normalization, not counts of all labeled cubic classes. Output is \((d,\text{squarefree only},\text{largest critical count},\text{multiplicity},\text{largest spanning critical count},\text{multiplicity})\).

~~~js
const mod=x=>(x%3+3)%3;
const vectors=d=>Array.from({length:3**d},(_,j)=>
  Array.from({length:d},(_,i)=>Math.floor(j/3**i)%3));
function rank(V,d){
 const rows=[];
 for(const v of V){const t=v.slice();
  for(let i=0;i<d;i++)if(t[i]){
   if(!rows[i]){rows[i]=t.map(x=>mod(x*t[i]));break;}
   const f=t[i];for(let k=i;k<d;k++)t[k]=mod(t[k]-f*rows[i][k]);
  }
 }
 return rows.filter(Boolean).length;
}
function census(d,onlyFree){
 const T=[];
 for(let a=0;a<d;a++)for(let b=a;b<d;b++)for(let c=b;c<d;c++)
  if(onlyFree?a<b&&b<c:a!==c)T.push([a,b,c]);
 const V=vectors(d).filter(v=>v.find(Boolean)===1);
 const tab=V.map(v=>Array.from({length:d},(_,j)=>T.map(I=>
    I.reduce((s,i,k)=>s+(i===j?I.reduce((m,h,l)=>l!==k?m*v[h]:m,1):0),0)%3)));
 let max=0,M=0,fmax=0,F=0;
 for(const w of vectors(T.length).slice(1)){
  const S=V.filter((_,i)=>tab[i].every(r=>r.reduce((s,a,k)=>s+a*w[k],0)%3===0));
  if(S.length>max){max=S.length;M=0;}
  if(S.length===max)M++;
  if(onlyFree||rank(S,d)===d){
   if(S.length>fmax){fmax=S.length;F=0;}
   if(S.length===fmax)F++;
  }
 }
 return [d,onlyFree,max,M,fmax,F];
}
console.log([census(3,false),census(4,true),census(5,true)]);
~~~

Expected output: \([3,\mathrm{false},4,104,3,468]\), \([4,\mathrm{true},10,32,10,32]\), \([5,\mathrm{true},31,340,31,340]\).
