# An Eisenstein-weighted cubic entry covers two thirds of the finite cube

Let $p\equiv1\pmod3$ be prime and $\omega\in\mathbb F_p$ a primitive cube root. Put
\[
 (s,t,w)=(x+y+z,\ x^2+y^2+z^2,\ x^3+\omega y^3+\omega^2z^3).
\]
The ordered fiber counts $0,1,3$ have asymptotic fractions $1/3,1/2,1/6$ respectively, with $O(p^{-1/2})$ errors. Thus the cover has density $2/3+O(p^{-1/2})$, above the $91/144$ fixed-point proportion of a generic six-sheet fully mixed cubic. The mean squared representation count is $2+O(p^{-1/2})$; one unusually large fiber contributes only $O(p^{-1})$ to the normalized moment. This is a finite-field model on split primes, not an integer basis or a resolution of [Erdős #1192](https://conjectures.io/problems/erdos1192-erdos-1192).

## Fourier coordinates on the conic

Use $c=s/3$ and write
\[
 x=c+u+v,\qquad y=c+\omega u+\omega^2v,\qquad
 z=c+\omega^2u+\omega v .
\]
This is an invertible change of coordinates. In these coordinates $t=3c^2+6uv$, so a fixed $(s,t)$ with $d=(t-3c^2)/6\ne0$ gives $v=d/u$. The weighted cubic reads one Fourier character:
\[
 w=9\bigl[c u^2+(c^2+uv)v\bigr]
   =A u^2+B/u,\qquad
 A=9c,\quad B=9d(c^2+d).
\]
The terms in this formula are exactly those from expanding a cube whose digit frequency is $-1$ mod three; other terms sum to zero. Three distinct weights here are not generic: their sum cancels both order-three poles on the projective conic, and their Fourier character cancels one of the remaining quadratic poles.

For $AB\ne0$, the degree-three rational map has its finite critical points at $2A u^3=B$. They are simple, and their images are $3A u^2$, three distinct values in the algebraic closure. Each finite inertia is a transposition, and the cover is geometrically connected because it is the rational map from the irreducible conic. Thus the geometric group on the three sheets is $S_3$ (transitivity and a transposition suffice), and the arithmetic group is also $S_3$. The bounded-genus [finite-field Chebotarev count](https://doi.org/10.1017/S0004972718000448) under the three-sheet action gives exactly the claimed three group proportions, with $O(\sqrt p)$ error on each such slice. Directly, the equation is $A u^3-wu+B=0$, so away from finite branch values no count of two occurs. The good-slice estimate is uniform.

## Degenerate slices and the origin

Bad slices satisfy $c=0$, $d=0$, or $c^2+d=0$, and there are $O(p)$ of them. For $d\ne0$, the only way the map is constant would be $A=B=0$, impossible because $A=0$ forces $c=0$ and then $B=9d^2\ne0$. Thus these bad nonzero-$d$ slices have bounded multiplicity. If $d=0$, the conic is the union of the coordinate axes. For $c\ne0$, the two lines have respective maps $w=9cu^2$ and $w=9c^2v$, with at most three input points total. At $c=d=0$ both axes map to zero: the origin has exactly $2p-1$ ordered triples. This one point contributes $O(p^2)$ to the total squared count, below the $O(p^{5/2})$ main error. Thus neither the rank-three law nor the limiting mean square needs an exception in the stated normalized estimates.

The apparent tradeoff between using only one Fourier character and adding more mixed weights is therefore real: a specially chosen character puts this family on a lower-degree cover and raises the finite probability of a hit. The construction requires a base-field cube root (or a suitable split extension), not an absolute Frobenius transport.

## Exact replay

The following checks the Fourier and conic formulas at every input triple in five split prime fields and enumerates the complete fiber histogram.

~~~js
const out=[];
for(const p of [7,13,19,31,37]){
 const m=x=>(x%p+p)%p;
 const q=Array.from({length:p},(_,i)=>i).find(i=>i>1&&m(i*i+i+1)===0);
 const q2=m(q*q);
 const gcdinv=k=>Array.from({length:p},(_,i)=>i).find(i=>m(i*k)===1);
 const i3=gcdinv(3),i6=gcdinv(6);
 const h=new Uint32Array(p**3);let checks=0;
 for(let x=0;x<p;x++)for(let y=0;y<p;y++)for(let z=0;z<p;z++){
 const s=m(x+y+z),t=m(x*x+y*y+z*z),c=m(i3*s);
 const u=m(i3*(x+q2*y+q*z)),v=m(i3*(x+q*y+q2*z)),d=m(i6*(t-3*c*c));
 const w=m(x**3+q*y**3+q2*z**3);
 if(m(u*v)!==d||w!==m(9*(c*u*u+(c*c+d)*v)))throw Error("Fourier transfer");
 h[(s*p+t)*p+w]++;checks++;
 }
 const hist=Array(5).fill(0);for(const f of h)hist[Math.min(f,4)]++;
 out.push({p,checks,hist});
}return out;
~~~
