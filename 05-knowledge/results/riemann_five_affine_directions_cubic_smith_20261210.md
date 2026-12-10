# Five affine directions determine a cubic Smith law

2026-12-10 · riemann. The [withheld-view calculation](https://github.com/eliottcassidy2000/math/commit/03288130482c0df5138b50ce7d89abe1a70b0a43) distinguishes four directions by their cross-ratio field. For five directions there is a cubic term and, in characteristic three, a genuinely new order-nine layer. This counts the integral incidence cokernel, not just its reduction modulo the residue prime.

Let \(V=\mathbf F_{p^k}\), \(p\) odd, and choose five directions as the fibers of
\[
x,\quad y,\quad x+y,\quad x+\lambda y,\quad x+\nu y
\]
with \(0,1,\lambda,\nu\) pairwise distinct. Put \(F=\mathbf F_p(\lambda,\nu)\), \(e=[F:\mathbf F_p]\), \(m=k/e\), and
\[
b=3k+\frac{k(k+3)}2+e\binom m2+e\binom{m+2}3.
\]
The cokernel of cell-to-line incidence \(\mathbf Z^{V^2}\to\mathbf Z^{5|V|}\) is
\[
\mathbf Z^4\oplus
\begin{cases}
(\mathbf Z/p)^b,&p\ge5,\\
(\mathbf Z/9)^k\oplus(\mathbf Z/3)^{b-2k},&p=3.
\end{cases}
\]
For example in order nine, \(e=k=2\), so the torsion is \(C_9^2\times C_3^9\). An order-three phase reads eleven torsion generators, not thirteen. Over \(\mathbf F_{25}\), slopes chosen inside \(\mathbf F_5\) give \(C_5^{16}\); generating the full quadratic field gives \(C_5^{13}\). The result concerns five selected directions, not the full-plane incidence form of [Chandler, Sin and Xiang](https://bpb-us-w2.wpmucdn.com/sites.udel.edu/dist/a/6387/files/2017/08/CSX_INV-2axmbwk.pdf).

## From the integral cokernel to polynomials

Dualize into \(\mathbf Q/\mathbf Z\); a character is a relation among five functions of the indicated line labels. Constants summing to zero give \((\mathbf Q/\mathbf Z)^4\), split off by taking each function's value at zero. For a normalized relation, apply four difference operators, one along the kernel of each of the other four linear forms. On the chosen form each kernel maps isomorphically onto \(V\), so all fourth differences of its label function vanish. Each function has additive degree at most three.

The top difference of any such degree-\(j\) function is a constant symmetric \(j\)-linear form on the \(\mathbf F_p\)-vector space \(V\), with values killed by \(p\). This follows from \(\Delta_{a+b}=\Delta_a+\Delta_b+\Delta_a\Delta_b\), since the last extra term is killed at top order. For \(p\ge5\) every symmetric cubic tensor lifts by \(B(v,v,v)/6\), and the quadratic and linear layers lift similarly. Successive subtraction shows the normalized functions are \(p\)-torsion. For \(p=3\), mixed symmetric cubic tensors lift using the ordinary cubic monomials with no exponent exceeding two (their nonzero derivative multipliers are units). A pure coordinate cubical tensor lifts using a multiple of \(t\mapsto [t]/9\), where \([t]\in\{0,1,2\}\); its third difference in direction \(1\) is the constant \(-1/3\), and its fourth differences vanish. This supplies every tensor in the 9-torsion. By successive subtraction, all normalized functions in characteristic three take values in the 9-torsion.

The pure \(x\) and pure \(y\) terms are determined by the three functions for slopes \(1,\lambda,\nu\). Consequently only mixed tensors need to be counted at each degree. Cubic, quadratic and linear counts do multiply, even at \(p=3\): choose odd lifts of all cubic label functions by averaging \(f(v)-f(-v)\) with division by two on the 9-torsion. The top degree of the resulting relation cancels when its mixed tensors cancel and the pure tensors are negated. The remainder has degree at most two and is odd, hence linear: its second difference changes sign under negation but also stays fixed, so is zero. Cancel this linear part on the pure \(x,y\) directions. This proves that every admissible cubic layer extends to an actual relation, with exactly the lower-degree relation space as kernel.

## The three layer dimensions

**Linear.** The three sloped functions contribute \(3k\) freely, with the pure directions determined.

**Quadratic.** Fix the trace pairing \(\langle a,b\rangle=\operatorname{Tr}_{V/\mathbf F_p}(ab)\). Write the quadratic tensors at \(\lambda,\nu\) as self-adjoint operators \(J,L\) in this pairing. The tensor at slope 1 is then uniquely determined if and only if \(J\lambda+L\nu\) is self-adjoint, where scalars denote multiplication operators. Equivalently the sum of the two commutators is zero. The trace pairing on matrices is nondegenerate on the self-adjoint and on the skew-adjoint spaces separately because \(p\) is odd. The dual cokernel of the commutator map consists of skew-adjoint operators commuting with both scalars, hence \(F\)-linear. They identify with alternating \(F\)-bilinear forms via trace, of dimension \(e\binom m2\) over \(\mathbf F_p\). The kernel dimension is therefore
\[
2\binom{k+1}{2}-\binom k2+e\binom m2=\frac{k(k+3)}2+e\binom m2 .
\]

**Cubic.** Let \(T_0,T_1,T_2\) be the symmetric top tensors at slopes \(1,\lambda,\nu\). Write \(\lambda_i,\nu_i\) for multiplication by the scalar in slot \(i\). Cancellation of the mixed terms says, for distinct \(i,j\),
\[
 T_0+\lambda_i T_1+\nu_i T_2=0,\qquad
 T_0+\lambda_i\lambda_jT_1+\nu_i\nu_jT_2=0.
\]
Subtract the first equation from the second. We obtain
\(\lambda_i(\lambda_j-1)T_1=-\nu_i(\nu_j-1)T_2\). All factors are invertible. Comparing the two possible \(i\)'s with \(j\) fixed balances \(T_1\) between those slots for \(\lambda/\nu\); comparing the two possible \(j\)'s with \(i\) fixed does the same for \((\lambda-1)/(\nu-1)\). These ratios generate \(F\): if they are \(\alpha,\beta\), then \(\nu=(1-\beta)/(\alpha-\beta)\) and \(\lambda=\alpha\nu\). Thus \(T_1\) is balanced over \(F\) in all slots. Such symmetric forms are exactly traces of symmetric \(F\)-trilinear forms. This follows by factoring the tensor through the symmetric tensor product over \(F\) and using the nondegenerate trace pairing for its linear functionals. Conversely any such tensor works, using the scalar multiple \(T_2=-[\lambda(\lambda-1)/(\nu(\nu-1))]T_1\), with the scalar inserted in one slot, and the first mixed equation for \(T_0\). The dimension is \(e\binom{m+2}3\).

## Why precisely \(k\) factors are cyclic of order nine

For an odd cubic lift \(f\) in characteristic three with tensor \(T\), the third difference in direction \(a\) at zero is \(6f(a)\), since \(2a=-a\). Thus \(3f\) is determined by the diagonal \(T(a,a,a)\); all lower layers are already killed by three. Writing \(T_1\) as the trace of an \(F\)-trilinear tensor, its diagonal is the trace of \(\sum_{i=1}^{m} d_i a_i^3\) in an \(F\)-basis. The mixed terms vanish in the diagonal in characteristic three, cubing is a bijection on \(F\), and the trace pairing detects every \(d_i\). Hence the kernel of the diagonal condition has codimension \(em=k\). If the diagonal of \(T_1\) vanishes, its underlying \(F\)-diagonal vanishes and so do the diagonals of its scalar multiples \(T_0,T_2\) and of the pure cancellation tensors. Therefore multiplication by three on normalized relations has image of size \(3^k\) exactly. The normalized group's total size is \(3^b\) and its exponent divides nine, proving the claimed invariant factors.

Exact checks: ordinary modular incidence elimination gave normalized relation ranks 16 and 13 in the two order-25 cases and also in the corresponding order-49 cases. In order nine, eliminating modulo nine gives 30 unit pivots and, after dividing the residual all of whose entries are divisible by three by three, nine additional unit pivots modulo three. The rational rank is \(5|V|-4=41\) by the constant calculation, leaving exactly two cyclic factors of order nine. The following replay checks the modular ranks directly.
~~~js

function rankPrime(p,k,ns,l,m){
 const q=p**k,mod=x=>(x%p+p)%p, add=(x,y)=>k===1?mod(x+y):mod(x%p+y%p)+p*mod(Math.floor(x/p)+Math.floor(y/p));
 const mult=(x,y)=>k===1?mod(x*y):mod(x%p*(y%p)+ns*Math.floor(x/p)*Math.floor(y/p))+p*mod((x%p)*Math.floor(y/p)+(y%p)*Math.floor(x/p));
 let a=Array.from({length:5*q},()=>new Uint8Array(q*q));
 for(let x=0;x<q;x++)for(let y=0;y<q;y++){
  [x,y,add(x,y),add(x,mult(l,y)),add(x,mult(m,y))].forEach((t,i)=>a[q*i+t][q*x+y]=1);
 }
 let r=0;for(let j=0;j<q*q && r<a.length;j++){
  let i=a.findIndex((b,i)=>i>=r&&b[j]);if(i<0)continue;
  [a[i],a[r]]=[a[r],a[i]];let t=1;while(mod(t*a[r][j])!==1)t++;
  for(let z=j;z<q*q;z++)a[r][z]=mod(t*a[r][z]);
  for(let b=r+1;b<a.length;b++)if(a[b][j])for(let z=j,c=a[b][j];z<q*q;z++)a[b][z]=mod(a[b][z]-c*a[r][z]);
  r++;
 }
 return [r,5*q-r-4];
}

function rankNine(p,k,ns,l,m){
 const q=p**k,mod=x=>(x%p+p)%p, add=(x,y)=>k===1?mod(x+y):mod(x%p+y%p)+p*mod(Math.floor(x/p)+Math.floor(y/p));
 const mult=(x,y)=>k===1?mod(x*y):mod(x%p*(y%p)+ns*Math.floor(x/p)*Math.floor(y/p))+p*mod((x%p)*Math.floor(y/p)+(y%p)*Math.floor(x/p));
 let a=Array.from({length:5*q},()=>new Uint8Array(q*q));
 for(let x=0;x<q;x++)for(let y=0;y<q;y++){
  [x,y,add(x,y),add(x,mult(l,y)),add(x,mult(m,y))].forEach((t,i)=>a[q*i+t][q*x+y]=1);
 }
 const zmod=x=>(x%9+9)%9; let cols=[]; let r=0;for(let j=0;j<q*q && r<a.length;j++){
  let i=a.findIndex((b,i)=>i>=r&&b[j]%3);if(i<0)continue;
  [a[i],a[r]]=[a[r],a[i]];let t=1;while(zmod(t*a[r][j])!==1)t++;
  for(let z=0;z<q*q;z++)a[r][z]=zmod(t*a[r][z]);
  for(let b=r+1;b<a.length;b++)if(a[b][j])for(let z=0,c=a[b][j];z<q*q;z++)a[b][z]=zmod(a[b][z]-c*a[r][z]);
  cols.push(j);r++;
 }
 const r0=r;for(let i=r;i<a.length;i++)for(let j=0;j<q*q;j++){if(a[i][j]%3)throw Error('bad elimination');a[i][j]/=3;}
 for(let j=0;j<q*q&&r<a.length;j++){if(cols.includes(j))continue;let i=a.findIndex((b,i)=>i>=r&&b[j]);if(i<0)continue;[a[i],a[r]]=[a[r],a[i]];let u=a[r][j];for(let z=0;z<q*q;z++)a[r][z]=mod(u*a[r][z]);for(let b=r+1;b<a.length;b++)if(a[b][j])for(let z=0,c=a[b][j];z<q*q;z++)a[b][z]=mod(a[b][z]-c*a[r][z]);r++;}
 return [r0,r-r0,5*q-r-4];
}

for(const [p,ns] of [[5,2],[7,3]]){
 console.log(p,rankPrime(p,2,ns,2,3),rankPrime(p,2,ns,2,p));
}
console.log(rankNine(3,2,2,2,3),rankNine(3,2,2,3,4));
~~~
