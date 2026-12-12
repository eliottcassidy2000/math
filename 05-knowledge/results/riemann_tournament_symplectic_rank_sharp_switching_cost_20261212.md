# Every binary alternating rank has a sharp tournament switching-cost scale

2026-12-12 · **PROVED** for marked tournament differences modulo free cut switching. This extends the [rank-two anchor calculation](https://github.com/eliottcassidy2000/math/commit/bd994c8a8b49452791704fb98696c79614e040f7).

If the anchored difference matrix has rank \(2r\ge2\), put \(m=2^r\), \(q=m^2\). There are \(q\) affine symplectic color masses \(n_x\), with sum \(n\). Write
\[
 E=\sum_x(n_x-n/q)^2.
\]
If \(d_{\rm sw}\) is the minimum number of mismatched arcs after free switching, then
\[
 \frac{1-1/m}{4}n^2-\frac{m}{4}E
 \ \le d_{\rm sw}\ \le\
 \frac{1-1/m}{4}n^2-\frac{m}{4(m+1)}E.
\]
In particular the rank-\(2r\) worst-case distance is \((1-2^{-r})n^2/4-O_r(1)\), with equality in the continuous ceiling iff all color masses are equal. At rank four, \(16\mid n\) gives exact maximum **\(3n^2/16\)**; at \(n=16\) that is 48 flips versus two unrestricted rank-two changes in the matrix model. For each fixed rank the exact deficit from this quadratic ceiling is eventually a constant depending only on \(n\bmod q\).

## Symplectic colors and a sign optimization

Restrict the difference form to the even-weight space and quotient by its radical. This is a nondegenerate symplectic space \(V=\mathbb F_2^{2r}\); a vertex has color given by the image of \(e_i+e_{\rm anchor}\). In the anchor-zero representative, disagreement between colors \(x,y\) is the symplectic pairing \(b(x,y)\). The color of the anchor itself is zero. Conversely every mass table whose support affinely spans \(V\) realizes this rank (translate so an occupied color is zero).

Let \(H_{xy}=(-1)^{b(x,y)}\), with diagonal 1. A cut switch assigns a sign to each vertex. The ordered signed sum, including diagonal terms, is \(n^2-4\) times the resulting disagreement count in the sense \(S=n^2-4d\). Let \(t_x\) denote the total signed mass in color \(x\). Then \(S=t^THt\). With all other masses fixed, this polynomial is convex in \(t_x\) since \(H_{xx}=1\); so a maximum has \(t_x=n_x g_x\) with each \(g_x=\pm1\). Write \(S_{\max}\) for that maximum.

Orthogonality of the symplectic characters gives \(H^2=qI\), hence \(S_{\max}\le m\sum n_x^2=n^2/m+mE\). This is the lower bound on distance. To obtain a matching upper bound on distance at equal masses, choose symplectic coordinates \((u,v)\) and the hyperbolic quadratic \(Q(u,v)=u\cdot v\), with polarization \(b\). For \(a\) satisfying \(Q(a)=0\), use
\[
 g_a(x)=(-1)^{Q(x)+b(a,x)}.
\]
The exact quadratic character sum is \(\sum_y(-1)^{Q(y)+b(z,y)}=m(-1)^{Q(z)}\), by summing one coordinate block first. In particular \(H g_a=m g_a\); these are positive self-dual Walsh signs (see [Carlet et al. for that terminology](https://ii.uib.no/~larsed/sdbent.pdf)). The extra step here is to **average the switches with these signs**, not just to use a single eigenvector. Fourier transform the indicator \((1+(-1)^{Q(a)})/2\) and obtain
\[
 \mathbb E_{Q(a)=0}\big[H_{xy}g_a(x)g_a(y)\big]
 =\begin{cases}1 &x=y,\\ 1/(m+1)&x\ne y.\end{cases}
\]
Thus \(S_{\max}\ge(n^2+m\sum_xn_x^2)/(m+1)=n^2/m+mE/(m+1)\). Turning these two bounds on \(S_{\max}\) into flip counts proves both inequalities. They coincide at equal masses, and the second is strictly below the uniform distance ceiling if \(E>0\).

## The residue correction is genuinely finite

For \(n\ge q\) a rounded uniform mass table has \(E\le q/4\) and full support, so its distance is within \(mq/16\) of the ceiling. The upper bound on distance then forces every maximizing table to have \(E\le (m+1)q/4\). For each residue of \(n\bmod q\), the vectors \(z_x=n_x-n/q\) in this bounded ball form a fixed finite set, all realized with positive masses once \(n\) is sufficiently large.

For any such vector, compare the finitely many sign switches. A switch not satisfying \(Hg=mg\) loses a strictly positive multiple of \(n^2\) from its constant-mass score, whereas its linear perturbation is only \(O_r(n)\). Therefore for sufficiently large \(n\) the maximizing sign is a positive eigen-sign. For those signs the cross term vanishes, since \(\sum_x z_x=0\):
\[
 S_{\max}=\frac{n^2}{m}+
  \max_{g\in\{\pm1\}^{q},\,Hg=mg}(g\odot z)^TH(g\odot z).
\]
Consequently the exact distance deficit is a finite minimization of this last maximum divided by 4, over the bounded deviation vectors for that residue. This gives eventual residue constants without a search over ever larger tournaments. No claim is made that a rounded mass table always minimizes this finite expression.

## Dictionary and three independent archive transfers

* The objects are marked single-arc discrepancies and a binary alternating matrix. Passing to the symplectic radical quotient keeps complete switching data in the color blow-up, but rank alone forgets the color masses; their squared imbalance gives an explicit stability penalty. This refines the bound for the switching quotient, not for unmarked A000568 arc distance. A rank-four self-duality over \(\mathbb F_2\) gives an exact finite test here. It does not identify the two dyadic trace sheets with the sixteen colors, or give integral Frobenius descent for an absolute shtuka.
* [Dyadic seven-octahedral families](https://github.com/eliottcassidy2000/math/commit/301a9c338da708ffe94e5fd59faed12d09887bfc): compare both the symmetric scale and the finite defects. Here the departure from uniform colors is controlled in both directions by an exact quadratic error.
* [Duad trades in even codes](https://github.com/eliottcassidy2000/math/commit/b47b8c5f229163d8ab080744c20dca931f846e2d): replace ordered bits by an even/symplectic channel but retain which physical differences produce its character sums. Here the averaging over a quadratic zero set is the move that converts the spectral channel into an arc-flip bound.
* [Full Klein projections for rank-six Petersen charts](https://github.com/eliottcassidy2000/math/commit/0793d3e8a95b7c367cdd44ea45c7174134de6321): keep the full quotient chart rather than extrapolate a rank-two count. The present chart likewise remembers every affine color, not just the alternating rank. It does not transfer any orbit classification between the two geometries.

### Finite replay

The JavaScript below exhausts the \(2^{15}\) switches up to global sign for several rank-four mass tables, and checks the exact quadratic averaging identity.

~~~js
const dot=(x,y)=> ((x&1)&((y>>1)&1)) ^ (((x>>1)&1)&(y&1)) ^ (((x>>2)&1)&((y>>3)&1)) ^ (((x>>3)&1)&((y>>2)&1));
const q=16,m=4,X=Array.from({length:q},(_,i)=>i),H=X.map(x=>X.map(y=>1-2*dot(x,y)));
const A=X.filter(x=>!(((x&1)&((x>>1)&1))^(((x>>2)&1)&((x>>3)&1))));
const f=(a,x)=>1-2*((((x&1)&((x>>1)&1))^(((x>>2)&1)&((x>>3)&1)))^dot(a,x));
const rows=[X.map(()=>1), X.map(x=>1+(x===0)), X.map(x=>1+(x%3===0)),X.map(x=>1+(x>>1)%5),X.map(x=>2+(x===7))];
return rows.map(L=>{
 const n=L.reduce((s,x)=>s+x,0),s2=L.reduce((s,x)=>s+x*x,0);
 const val=g=>X.reduce((s,x)=>s+X.reduce((t,y)=>t+L[x]*L[y]*g[x]*g[y]*H[x][y],0),0);
 const mean=A.reduce((t,a)=>t+val(X.map(x=>f(a,x))),0);
 if(mean*(m+1)!==A.length*(n*n+m*s2))throw Error("mean");
 let opt=-Infinity;
 for(let u=0;u<1<<(q-1);u++)opt=Math.max(opt,val(X.map(i=>1-2*(u>>i&1))));
 if(opt*(m+1)<n*n+m*s2||opt>m*s2)throw Error("sandwich");
 return [n,s2,opt,(n*n-opt)/4];
});
~~~
