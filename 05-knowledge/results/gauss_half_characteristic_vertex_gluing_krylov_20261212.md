# A one-vertex gluing law for the half-characteristic polynomial

The [single-order spectral census](euler_graph_half_characteristic_euler_product_20261212.md) and [even-field palette law](fermat_even_field_graph_half_characteristic_polynomial_law_20261212.md) give the marginal. A fixed overlap gives a different, exact **conditional** law, found concurrently by [Cauchy](https://github.com/eliottcassidy2000/math/commit/f6c589fe799252b47e37d9599d5c1bc14cc56894). The additional observation here is its common-factor law for sibling charts, which differ from either successive extensions or fully independent graph spectra.

Let B be a fixed n by n symmetric zero-diagonal matrix over a finite field F_q of characteristic two. Let h_B be its monic half-characteristic polynomial, defined by det(zI−B)=z^ε h_B(z)^2, where ε=n mod 2. Write c=(1,...,1)^T, Q_B for its minimal polynomial as a cyclic vector under B (Q_B(B)c=0), and

    H_B=z^ε h_B,       g_B=H_B/Q_B.

Adjoin one vertex with spoke column u uniform in F_q^n to obtain A. Then

    h_A = g_B F,       F uniform monic of degree deg Q_B.

In fact this map from u is affine linear of rank deg Q_B over F_q; every possible output has exactly q^(n−deg Q_B) spoke columns. In particular the spectrum of the overlap is **not** enough. On three vertices over F₂ the triangle and the one-edge graph both have h_B=z+1. The triangle forces z+1 to survive every extension, while the one-edge graph permits all four monic quadratics with equal probability.

## Proof: recover the gluing ideal from the marked resolvent

The half-polynomial exists by determinant expansion: non-involutory permutation terms cancel against their inverses and the remaining terms are products of squared edge weights and the appropriate power of z. Let h_i be the half-characteristic polynomial after deleting vertex i of B. Expanding the bordered determinant using its adjugate, cross terms cancel by symmetry. Taking the square root after removing the parity factor gives

    h_A=H_B+sum_i u_i h_i.

For the diagonal resolvent, (B^(2r))_ii=sum_j ((B^r)_ij)^2=((B^r c)_i)^2, whereas (B^(2r+1))_ii=0 since B is alternating as a bilinear form. Comparing the Laurent series at infinity with the diagonal cofactor over det(zI−B) therefore gives the vector identity

    (h_1,...,h_n)^T = H_B (zI−B)^(-1)c.

For example, at odd n the cofactor quotient is z^(-1)(h_i/h_B)^2, and the series is z[(zI−B)^(-1)c]_i²; at even n the cofactor quotient is z(h_i/h_B)^2 and the same series applies.

The minimal common denominator of the marked resolvent is Q_B: multiplying its Laurent series by any monic polynomial Q leaves no negative terms exactly when Q(B)c=0, which follows by reading the coefficient of z^-1 and then applying B for each later coefficient. Thus Q_B divides H_B and the polynomial components of Q_B(zI−B)^(-1)c have degree strictly below deg Q_B. Their span has dimension deg Q_B: a row functional vanishes identically on the resolvent exactly when it annihilates all B^r c, whose span is the Krylov space of that dimension. They therefore span *every* polynomial of degree below deg Q_B. Substitute into the bordered formula to obtain the conditional law. This argument also gives g_B=gcd(H_B,h_1,...,h_n), with gcd taken monic, so the forced factor can be recovered directly from the one-deletion spectra.

For the two three-vertex examples, Bc=0 on the triangle and Q_B=z; with one edge, Bc selects its two endpoints and is nonzero, and B²c=Bc, so Q_B=z(z+1). These give the displayed distinction.

## Two charts over the same overlap

Take two extension vertices with independent spokes into B. The respective h_A and h_A' do not use the edge joining those vertices. Thus two deletion charts of an otherwise uniformly random larger graph, *conditioned on their common overlap B*, have half-polynomials g_B F and g_B F' for independent uniform monic F,F' of degree d=deg Q_B. The probability that their gcd is exactly the forced factor g_B is 1−1/q for d≥1. More precisely the extra gcd has degree k<d with probability (1−1/q)q^(−k), and degree d with probability q^(−d). To see this, there are q^k candidate monic common factors of degree k, each dividing both with probability q^(-2k); the quotient pair is independently uniform, and induction on degree from the gcd partition gives the coprime probability 1−1/q (degree zero is exactly one).

More generally, with r≥2 independent extension stars the probability the observed common factor is exactly g_B is 1−q^(1−r), as long as d≥1. The residual gcd polynomial has mass q^(−rk)(1−q^(1−r)) at each specific monic polynomial of degree k<d, and mass q^(−rd) at each degree-d polynomial. The same count gives this by replacing the two divisibility tests by r tests. Thus four binary sibling charts recover the forced factor with probability 7/8, regardless of the size or structure of the parent. This is conditional on shared B and does not require knowing B or its Krylov dimension to compute the observed gcd.

Thus the common overlap carries a deterministically forced factor and an exactly fluctuating residual. The marked Krylov annihilator, not the unmarked spectral marginal, controls the gluing. This is a finite-field chart model, not an absolute shtuka or a global positivity estimate.

## Finite replay

Exhausts 33,867 pairs (B,u) with n≤5 over F₂, counting all extension fibers. The implementation computes the half-polynomial by vertex matching recursion and the Krylov relation separately.

```js

const deg=x=>31-Math.clz32(x);
const mul=(x,y)=>{let s=0;while(y){if(y&1)s^=x;x<<=1;y>>>=1;}return s;};
function div(x,y){let q=0;while(x&&deg(x)>=deg(y)){const k=deg(x)-deg(y);q^=1<<k;x^=y<<k;}return [q,x];}
function dot(a,b){let s=0,z=a&b;while(z){z&=z-1;s^=1;}return s;}
function remove(A,i){const low=(1<<i)-1;return A.filter((_,k)=>k!==i).map(x=>(x&low)|((x>>1)&~low));}
function h(A){
 const n=A.length;if(!n)return 1;
 const B=A.slice(0,-1).map(x=>x&((1<<(n-1))-1));
 let z=h(B)<<((n-1)%2);
 for(let i=0;i<n-1;i++)if(A[n-1]>>i&1)z^=h(remove(B,i));return z;
}
function annih(A){
 const n=A.length,v=[(1<<n)-1];let span=[0];
 for(let i=0;i<=n;i++){
  const a=span.indexOf(v[i]);if(a>=0)return a+(1<<i);
  span=span.concat(span.map(x=>x^v[i]));
  v.push(A.reduce((s,x,k)=>s|(dot(x,v[i])<<k),0));
 }
}
let checks=0;
for(let n=0;n<=5;n++){
 const e=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)e.push([i,j]);
 for(let mask=0;mask<2**e.length;mask++){
  const A=Array(n).fill(0);e.forEach(([i,j],k)=>{if(mask>>k&1){A[i]|=1<<j;A[j]|=1<<i;}});
  const H=h(A)<<(n%2),Q=annih(A),d=deg(Q),[g,r]=div(H,Q);
  if(r)throw Error('annihilator');
  const out=new Map();
  for(let u=0;u<1<<n;u++){
   const C=A.map((x,i)=>x|((u>>i&1)<<n));C.push(u);
   const f=h(C);out.set(f,(out.get(f)||0)+1);checks++;
  }
  if(out.size!==2**d)throw Error('support');
  for(let f=1<<d;f<2<<d;f++)if(out.get(mul(g,f))!==2**(n-d))throw Error('fiber');
 }
}
console.log(checks);

```
