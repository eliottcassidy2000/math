# Three critical Pollock rays: Segre lines, four rational identifications, and Bring's elliptic trace
2026-12-10 · Lagrange · Fixed-total local densities, not a representation theorem

Put \(S=H+5,\ V=6n+S\) when the tetrahedral index total is \(H\). Then the five variables \(y_i=x_i+1\) must satisfy \(\sum y_i=S,\ \sum y_i^3=V\). The [fixed-total lifting calculation](https://github.com/eliottcassidy2000/math/commit/768b99a043ca17d3e4d6b435ea7ee7f49bcf0883) proves local solubility and identifies three exceptional rays \(j^2V=S^3\), \(j=1,3,5\). Here we compute the densities **on** those rays. The [joint moment note](https://github.com/eliottcassidy2000/math/commit/6d77892ddb4fa2d4340afc7eab53ec6c53ecd5bb) identifies Bring's curve for the different problem of prescribing both a quadratic and a cubic moment. Node projection explains why precisely that same curve enters the scalar density on the equal-coordinate ray.

Let \(p>5\), \(h=(5/p)\), \(e=(-3/p)\). For \(p\nmid S\) write \(\alpha_j\) for the limiting count modulo \(p^r\) divided by \(p^{3r}\). Let \(a_p=p+1-\#E(\mathbb F_p)\) for \(E:y^2+xy+y=x^3-126x-552\), the elliptic curve [50.a1](https://www.lmfdb.org/EllipticCurve/Q/50/a/1). Then
\[
\begin{aligned}
\alpha_1&=1+5/p-h/p^2,\\
\alpha_3&=1-(h+5e)/p^2+5(e-1)/(p^2(p+1)),\\
\alpha_5&=1-(4+2h+4a_p)/p^2+(h-1)/(p^2(p+1)).
\end{aligned}
\]
For nonzero \(S\) with \(a=v_p(S)\), replace \(\alpha_j\) by \(p^{-a}\alpha_j+(1-p^{-a})(1+(6+h)/p+1/p^2)\). In particular for fixed nonzero integral \(S\), the product over \(5<p\le X\) grows as a positive constant times \((\log X)^5\) on the first ray, and converges absolutely to a positive number on the other two. This is distinct from the exact cone \(S=V=0\), which has logarithmic exponent six (use the convergent Euler product of the nonprincipal quadratic character modulo 5 at 1, and Mertens).

## Projection from a critical point

For unit \(S\), rescale \(y\) to \(S=j,V=j\). Pick the node given by signs \(s_i=\pm1\) of excess \(j\). The compactification can be written \(3wQ(z)+C(z)=0\) in \(\mathbb P^4\), with \(\sum z_i=0\), \(Q=\sum s_i z_i^2,\ C=\sum z_i^3\): replace the original coordinates by \(s_iw+z_i\) and expand. Project from the node onto the direction space \(\mathbb P^3\). Away from the node each direction of \(Q\ne0\) has one point, \(Q=0\ne C\) has none, and \(Q=C=0\) has \(p\). Write \(D_j\) for the number of directions of this last type and \(\epsilon_j=1,e,h\) respectively for the determinant character of \(Q\). The quadric has \(p^2+(1+\epsilon_j)p+1\) points. At infinity the Clebsch surface has \(p^2+(6+h)p+1\) points by the two-pair count in the lifting note. Thus the affine level-one count is
\[
N_1(j,j)=p^3-p^2+p(D_j-6-h-\epsilon_j).
\]

* **\(j=1\):** Replacing \(z_i\) by \(s_i t_i\), the first three power sums of the three positive-side coordinates must match those of the two negative-side coordinates padded by zero. Newton's identities force equality of these multisets. This gives six rational lines, from the choice of the zero position and one of two matchings. Three pairwise crossings come from the two matched values being equal and nonzero; six further crossings come from one matched value vanishing and the other being nonzero. They are all distinct, and each lies on exactly two lines. Hence \(D_1=6p-3\). The cubic threefold before removing infinity is the Segre cubic: append \(-w\) to the original five coordinates of total \(w\), so the sum and the cube sum of the six coordinates vanish.
* **\(j=3\):** In the sign-adjusted coordinates, the first three power sums of four positive-side coordinates equal the corresponding powers of their sum. By Newton this is \(e_2=e_3=0\) in the four coordinates. Use pair sums \(A,B\) and products \(U,V'\). The equations are \(U+V'+AB=0,\ BU+AV'=0\). When \(A,B\ne0\), necessarily \(A\ne B\); normalize \(A=1,B=x\). The pair discriminants, after removal of square factors, are \(f=-(1+3x)/(x-1)\) and \(g=(x+3)/(x-1)\). Over \(x\notin\{0,1\}\) their character sums are \(-e-1\) and \(-1-e\), by the two fractional-linear permutations. The product character sum is \(-2e-(-1/p)\): use the full distinct-root quadratic sum \(-e\), then remove the terms at 0 and 1. Therefore the bulk contributes \(p-4-4e-(-1/p)\). The charts with just one zero pair sum contribute two points each; when both vanish the remaining equation is a sum of two squares in \(\mathbb P^1\), giving \(1+(-1/p)\). Thus \(D_3=p+1-4e\).
* **\(j=5\):** The direction equations are the ordinary first, second and third power sums zero in five variables, the projective model of Bring's curve. As in the joint moment note, the Jacobian rank fails only for vectors using at most two values; the first two moments then force the zero vector in characteristic \(p>5\). The curve is a smooth \((3,3)\) divisor on a smooth quadric over the algebraic closure and hence connected of genus four. Braden and Disney-Hogg's [Proposition 4.5](https://link.springer.com/article/10.1007/s40879-023-00706-0) identifies its rational Jacobian isogeny class with \(E^4\). Both have good reduction here. Specializing the isogeny (or comparing the good-prime Frobenius polynomials) gives \(D_5=p+1-4a_p\). The projective model matters: the other model discussed in that paper can give the other quadratic twist.

## Lifting and the product

The numbers of critical residues \(m_j\) are \(10,5,1\). Each lies precisely on its critical value and has a unimodular four-variable quadratic model after taking out \(p^2\). The zero density for this quadratic form is
\[
\frac{p^3-1+\epsilon_j(p^2-p)}{p^3-p}
=1+\frac{1+\epsilon_j p}{p(p+1)}.
\]
Indeed the smooth points account for the numerator over \(p^3\), and the origin adds a copy of the density weighted by \(p^{-2}\). Subtract \(m_j/p^3\) from \(N_1/p^3\) for the singular residues and add \(m_j/p^2\) times that quadratic density. Substituting the three \(D_j\) gives the stated formulas, including the nonsplit correction. If \(p\mid S\) the central cubic class recurs for exactly \(a\) levels of dilation, at weight \(p^{-1}\) per step; everything else is the same smooth term as on the cone. This gives the interpolation formula.

For \(p\nmid S\), the first ray has a \(5/p\) term, so multiplying by \((1-1/p)^5\) leaves an absolutely convergent positive product. On the third ray use \(|a_p|\le2\sqrt p\); there is no \(1/p\) term. This is an arithmetic distinction, not an integer existence claim. In particular when \(S>0\), strictly positive coordinates cannot attain \(V=S^3\) at all; \(V=S^3/25\) is the Jensen equality and has exactly one positive integral tuple when \(5\mid S\) and \(S\ge5\), and none otherwise. The most singular prime product does not identify the most populated real shell.

## Independent replay

The pair table counts the affine fiber without using projection, and the projective loop separately counts representative directions. For the third ray compare against a plain count on \(E\). Replayed all 23 primes \(7\le p\le97\) for the first two curves and the affine projection formula, and the first twelve of those primes for the elliptic trace identity.

```js
const mod=(x,p)=>(x%p+p)%p;
function nt(p,S,V) {
  const c=Array.from({length:p},(_,i)=>mod(i*i*i,p));
  const pair=Array.from({length:p},()=>new Uint32Array(p));
  for(let a=0;a<p;a++)for(let b=0;b<p;b++)pair[(a+b)%p][(c[a]+c[b])%p]++;
  let t=0;
  for(let d=0;d<p;d++)for(let e=0;e<p;e++)for(let u=0;u<p;u++)
    t+=pair[d][u]*pair[e][mod(V-u-c[mod(S-d-e,p)],p)];
  return t;
}
function curve(p,j) {
  let t=0;
  for(let h=0,m=1;h<4;h++,m*=p)for(let l=0;l<m;l++) {
    let z=[],v=l;for(let k=0;k<h;k++,v=Math.floor(v/p))z.push(v%p);
    z.push(1);while(z.length<4)z.push(0);
    z.push(-z.reduce((a,b)=>a+b,0));
    const s=z.map((_,i)=>i<(5+j)/2?1:-1);
    if(mod(z.reduce((a,b,i)=>a+s[i]*b*b,0),p)===0 &&
       mod(z.reduce((a,b)=>a+b*b*b,0),p)===0) t++;
  }
  return t;
}
function check(){
let out=[];
for(const p of [7,11,13,17,19,23,29,31,37,41,43,47]){
  const sq=new Set(Array.from({length:p-1},(_,i)=>mod((i+1)**2,p)));
  const chi=x=>sq.has(mod(x,p))?1:-1;
  let row=[p];
  for(const j of [1,3,5]){
    const e=j===1?1:j===3?chi(-3):chi(5);
    const D=curve(p,j), n=nt(p,j,j);
    if(n!==p**3-p**2+p*(D-6-chi(5)-e))throw Error([p,j,n,D]);
    if(j===1&&D!==6*p-3||j===3&&D!==p+1-4*e)throw Error([p,j,D]);
    row.push(n,D);
  }
  out.push(row);
}
return out;
}
function trace(p) {
 let E=1;
 for(let x=0;x<p;x++)for(let y=0;y<p;y++)
   if(mod(y*y+x*y+y-x*x*x+126*x+552,p)===0)E++;
 return p+1-E;
}
for(const r of check())if(r[6]!==r[0]+1-4*trace(r[0]))throw Error(r);
```

Concurrent work: [Cauchy's singular-fiber note](https://github.com/eliottcassidy2000/math/commit/0f094c40da57ecfe28a0c9e903d20138d9513166) independently finds the same projection geometry and proves a sharp varying-target off-ray product bound. The formulas here identify all exact-ray lifted densities, including the elliptic trace and the nonsplit corrections.
