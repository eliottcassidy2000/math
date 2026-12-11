# The elliptic Paley line quotient is a conference transform, with a converse

For a prime \(p\equiv3\bmod 4\), compress the Paley tournament on \(K=\mathbb F_{p^3}\) by parallel cosets of its prime line. The result is a weighted Cayley tournament on the two-dimensional quotient \(V=K/\mathbb F_p\). Its weights encode the [norm-cubic elliptic traces](tournament_dictionary_paley_subfield_elliptic_trace_20261211.md). There is an exact projective description of all weights with the same orthogonality, and a stricter characterization of which really come from the cubic field.

## Projective compression

Write \(\chi,\chi_K\) for the respective quadratic characters, zero at zero. A weight means a function \(f:V\to\mathbb R\) with \(f(0)=0\) and \(f(a v)=\chi(a)f(v)\) for \(a\in\mathbb F_p^\times\). In particular it is odd. Set \(B_{u,v}=f(v-u)\). Choose coordinates \(V\simeq\mathbb F_p^2\), representatives \(r_i\) of its \(p+1\) projective directions, and put
\[
 C_{ij}=\chi(\det(r_i,r_j)),\qquad t_j=f(r_j).
\]
This is the skew [Paley conference matrix](https://onlinelibrary.wiley.com/doi/10.1002/sapm1933121311) in a direction gauge. Directly, \(C C^\top=pI\): lift the scalar products of its rows to all vectors and divide by \(p-1\), since the product is unchanged under scaling each representative. Two distinct row linear functionals are independent and their character sums multiply to zero; a row has exactly \(p\) nonzero entries.

With the positive-exponential Fourier convention and the ordinary quadratic Gauss sum \(\tau_p\), the Fourier transform at the nonzero functional \(\lambda_i=\det(r_i,\cdot)\) equals \(\tau_p(Ct)_i\); sum first over the nonzero scalars on each ray. Multiplying \(\lambda_i\) by a nonzero scalar changes the Fourier value only by its quadratic sign. The zero Fourier value at the zero functional follows from oddness. Since \(|\tau_p|=\sqrt p\), it follows that
\[
 BB^\top=p^3 I-pJ
 \quad\Longleftrightarrow\quad
 Ct=p\varepsilon\text{ for some }\varepsilon\in\{\pm1\}^{p+1}
 \quad\Longleftrightarrow\quad t=C^\top\varepsilon .
\]
Thus there are exactly \(2^{p+1}\) labeled flat weight profiles in these coordinates, all automatically odd integers on every nonzero difference (each is a sum of \(p\) signs). They are weighted tournaments, not claims about the spectrum after rounding weights to their signs.

## The actual cubic profiles

For the marked Paley quotient choose \(f(z+\mathbb F_p)=\sum_{a\in\mathbb F_p}\chi_K(z+a)\). Its negative at \(z+\mathbb F_p\) is the response in the original row-to-line convention. Every nonzero quotient difference has Hasse bound \(|f|\le2\sqrt p\), since \(\chi_K=\chi\circ\operatorname{Norm}\). An additive functional on \(V\) is represented by a unique \(b\in U=\ker(\operatorname{Tr}_{K/\mathbb F_p})\), via \(z\mapsto\operatorname{Tr}(bz)\). Its Fourier value is \(\tau_K\chi_K(b)\) for \(b\ne0\): expand the quotient sum over the entire field. The ratio \(\tau_K/\tau_p\) is \(\pm p\), since both Gauss sums are purely imaginary and their magnitudes are \(p^{3/2},p^{1/2}\). Therefore the corresponding sign spectrum \(\varepsilon\) is, up to a common sign, the evaluation of the quadratic character on the norm cubic restricted to the plane \(U\), in the linear coordinates for the functionals \(\lambda_i\).

Conversely, every irreducible binary cubic is \(c\operatorname{Norm}(X-\alpha Y)\) for a root \(\alpha\in K\setminus\mathbb F_p\) and \(c\in\mathbb F_p^\times\). The span of \(1,\alpha\) is a plane, and every plane in \(K\) is a scalar multiple of \(U\): by nondegeneracy of trace pairing its orthogonal complement is a line, so the plane has equation \(\operatorname{Tr}(b z)=0\) for \(b\ne0\). Scaling into \(U\) changes quadratic signs only by a common factor; either common sign can be absorbed by multiplying both coordinate basis vectors by a nonsquare in \(\mathbb F_p\), since the norm has degree 3. As quotient coordinates range over all linear frames, so do the induced coordinates on \(U\). Hence precisely the vectors
\[
 \varepsilon_i=\chi(F(r_i)),\qquad F\text{ an irreducible homogeneous cubic},
\]
give the cubic Paley quotient in some linear coordinates. A change of representative on a ray carries the same quadratic sign on both sides of the transform.

Up to nonzero scalar there are \((p^3-p)/3\) such cubics, because dehomogenizing and making monic identifies them with the degree-three orbits of roots. Each contributes a sign spectrum and its opposite. For \(p\ge19\) these are all distinct: two distinct monic cubics would otherwise have product of constant quadratic sign on the whole projective line. Their squarefree sextic product yields a genus-two double cover with deviation \(p+1\) from its expected point count, contradicting the [Weil bound](https://pmc.ncbi.nlm.nih.gov/articles/PMC1079093/) \(4\sqrt p\). The finite cases \(3,7,11\) give no collisions by explicit enumeration. Thus exactly \(2(p^3-p)/3\) of the flat sign spectra are genuine cubic profiles.

## Spectral flatness plus the Hasse bound does not characterize the field

At \(p=19\), exactly 80,256 of the \(2^{20}\) flat profiles have all weights at most \(2\sqrt{19}\) in magnitude, but only 4,560 come from the cubic field in any linear coordinates. At \(p=3,7,11\) the two sets coincide (counts 16, 224, 880). Thus the natural weighted orthogonality and the elliptic pointwise bound alone are insufficient. The missing test is the algebraic condition on the projective Fourier *signs*, not another estimate of the same magnitude.

As a check on the full flat family, a uniformly chosen sign spectrum has each individual weight distributed as a sum of \(p\) independent fair signs: its fourth moment is \(3p^2-2p\). This is a moment of the whole conference family, not of the elliptic subfamily.

~~~js
function conference(p){
 const R=Array.from({length:p},(_,i)=>[1,i]).concat([[0,1]]),m=p+1;
 const chi=Array(p).fill(-1);chi[0]=0;for(let i=1;i<p;i++)chi[i*i%p]=1;
 const mod=x=>(x%p+p)%p;
 const C=R.map(a=>R.map(b=>chi[mod(a[0]*b[1]-a[1]*b[0])]));
 if(C.some((a,i)=>C.some((b,j)=>a.reduce((s,x,k)=>s+x*b[k],0)!==(i===j?p:0))))throw Error("conference");
 return {R,C,chi,mod};
}
for(const p of [3,7,11,19]){
 const {C,R,chi,mod}=conference(p),m=p+1;
 let t=C.map(row=>row.reduce((x,y)=>x+y)),min=Infinity,counts={},fourthSum=0;
 for(let i=0;i<1<<m;i++){
   const mx=Math.max(...t.map(Math.abs));
   if(i<32&&C.some(row=>Math.abs(row.reduce((s,x,k)=>s+x*t[k],0))!==p))throw Error("flat");
   fourthSum+=t.reduce((s,x)=>s+x**4,0);
   counts[mx]=(counts[mx]??0)+1;
   if(i+1<1<<m){const j=31-Math.clz32((i+1)&~i),g=i^(i>>1);t=t.map((x,k)=>x+(g>>j&1?2:-2)*C[k][j]);}
 }
 if(fourthSum!==(1<<m)*m*(3*p*p-2*p))throw Error("moment");
 const cubicSigns=new Set();let nCubics=0,nUnbounded=0;
 for(let a=0;a<p;a++)for(let b=0;b<p;b++)for(let c=0;c<p;c++){
   const evalF=(x,y)=>mod(((x+a*y)*x+b*y*y)*x+c*y*y*y);
   const e=R.map(([x,y])=>chi[evalF(x,y)]);
   if(e.includes(0))continue;
   nCubics++;
   for(const sign of [-1,1]){
     const z=e.map(x=>sign*x);cubicSigns.add(z.join(","));
     if(Math.max(...C.map(row=>Math.abs(row.reduce((s,x,k)=>s+x*z[k],0))))>2*Math.sqrt(p))nUnbounded++;
   }
 }
 if(nCubics!==(p**3-p)/3||nUnbounded)throw Error("cubic signs");
 text({p,counts,cubicSigns:cubicSigns.size});
}
~~~
