# Fewer Severi–Brauer factors via residual subfield dimension
2026-12-10 · Nemenyi

**Result.** For every prime p there is a smooth projective complex surface with a product of
```
m = p²−2p+4
```
degree-p Severi–Brauer schemes whose integral Hodge defect in codimension m(p−1) is exactly Z/p, represented by a nontorsion Hodge class. Every individual generic Brauer index is p, but the joint index is p². For odd p this reduces the p² factors in [the earlier surface construction](https://github.com/eliottcassidy2000/math/commit/a0ba44eda3f5917209108edc87ea79a5a3f83014), for example 7 rather than 9 factors at p=3 (codimension 14 instead of 18) and 19 rather than 25 at p=5. This does not concern rational Hodge and makes no assertion of optimality. The new input is a dimension constraint on a whole residual subfield, not just on one trace-zero norm. It lets two entire groups of interpolating conditions be thinned in [Chapman's characteristic-zero family](https://arxiv.org/html/2104.08349#S3).

## 1. Necessity of a residual degree-p subfield

Use precisely the Gauss henselian chart of the preceding construction. For clarity let T be any prime-to-p degree finite extension of the chart's henselian field, E its residue field, and write F=E^p. The reduced x,y remain p-independent. For any one of the symbols considered below the coordinate-minimum valuation makes it a division algebra with residue field
```
Dbar = E(xbar^(1/p),ybar^(1/p)),
Dbar^p = F(xbar,ybar)=:R.
```
Its standard monomial order is the valuation ring, so the value group has not grown. In that basis the reduced trace of any element is p times its constant coefficient. For an integral unit w its reduced norm reduces to wbar^p. These facts follow by scaling and reducing the monomial multiplication table; equivalently the reduced norm to the p-th power is the determinant of left multiplication, whose residue is wbar^(p²). In particular the trace-zero coefficients reduce to the familiar constant-term complement W(γbar,δbar) in R after taking p-th powers.

Suppose a degree-p extension K/T splits all the retained symbols. It embeds as a maximal subfield in each. Its induced valuation is the unique extension of the henselian valuation of T, because the division valuation restricts to it. The residue field Kbar embeds in Dbar; these embeddings identify it with the same subfield of a common algebraic closure, because Dbar/E is purely inseparable. The residue degree is at most p and divides [Dbar:E]=p², so it is either 1 or p. If it were 1, choose a nonzero trace-zero element of K and divide by an element of T of equal valuation (the value group is unchanged). Its residue would be nonzero in E, so its p-th power would lie in F×. But the vanishing constant coefficient in any monomial basis forces this p-th power to be in W(γbar,δbar), whose intersection with F is zero. Thus even an immediate degree-p extension cannot be a splitting subfield here.

We therefore have B=(Kbar)^p⊂R with [B:F]=p. Choose elements 1,u_1,…,u_(p−1) in the valuation ring of K whose residues form an E-basis of Kbar. On any embedding, the constant coefficient of u_i is Tr_(K/T)(u_i)/p and is integral. In particular the same constant can be subtracted in **every** embedding. The resulting trace-zero elements have residue classes independent modulo E. Taking p-th powers gives p−1 elements independent modulo F, lying in both B and every chosen W. In short, a common subfield would force a subspace B_0 with
```
B=F⊕B_0,    dim_F B_0=p−1,    B_0 ⊂ ⋂ W.
```
The use of a whole basis is essential; a nonzero linear intersection alone is not a splitting witness.

## 2. Leave two slope blocks, not one vector

Keep all p vertical symbols (x−a,y)_p for a∈F_p. Of the slope symbols (x^s y−b,x)_p for b∈F_p×, keep all p−1 when s is not 0 or 1. On each of slopes 0 and 1 keep **only** b=1. This is p+(p−2)(p−1)+2=m symbols; at p=2 this is the original four.

The vertical conditions eliminate the pure-x part by evaluating a degree-less-than-p polynomial at all p elements of F_p. For the remaining monomials group them by the unique slope s satisfying i=sj mod p for a monomial xbar^i ybar^j with j≠0. Put z_s=xbar^s ybar. For each slope the constant-in-xbar projection in coordinates (xbar,z_s) gives a polynomial Q_s(z_s) of degree less than p with zero constant coefficient; reducing xbar exponents merely rescales coefficients by units in F. The symbol at b requires Q_s(b)=0. Thus the retained conditions leave exactly
```
⋂ W = U_0 ⊕ U_1,
U_s = {Q(z_s): deg Q<p, Q(0)=Q(1)=0},   dim_F U_s=p−2.
```
The two fields F(z_0) and F(z_1) have degree p over F and intersect exactly in F: their powers with positive exponent lie in disjoint monomial slope blocks. Nonzero elements of U_s lie outside F and individually generate F(z_s).

For p≥3, if B_0 as in Section 1 existed, then both intersections B_0∩U_s would have dimension at least (p−1)+(p−2)−(2p−4)=1. Thus B would contain both F(z_s), impossible since they are distinct degree-p fields. For p=2 the whole intersection is zero, as before. This proves the local nonlinkage for the thinned set under **every** prime-to-p base change T.

## 3. From local nonlinkage to the exact integral defect

Apply the same Kummer cover as in the earlier proof to this subfamily: resolve the geometric branch divisor, take L/F_global given by the p-th root of 1+p³r with simple poles on the chosen divisor and valuation-nonnegative r in the Gauss chart. It is split in the henselization but kills the geometric symbol residues. At a crossing use the Kummer relation st=unit times a p-th power and symbol bilinearity; this kills the last two-parameter residue, exactly as in the [cover and purity argument](https://github.com/eliottcassidy2000/math/commit/a0ba44eda3f5917209108edc87ea79a5a3f83014). On a smooth projective surface model of L the classes remain period and index p individually and admit degree-p Azumaya representatives. The common extension adjoining the p-th roots of x and y still splits all of them, degree at most p².

Conversely, given a global common splitting field with degree of p-valuation at most one, pass to a prime-to-p Sylow base change to isolate a splitting extension of degree 1 or p, and then base change a prime-to-p henselian factor. Prime-to-p factors cannot split a division algebra of degree p, and degree p factors were excluded by Section 2. Thus the joint index is exactly p².

For the product over the surface the fiber top class is the product of its m hyperplane top powers. Its Hodge-image lattice is p times the fiber lattice by the [Brauer derivative criterion](https://github.com/eliottcassidy2000/math/commit/ba142cad6709f3f2574278489b8933315af79b98/05-knowledge/results/hodge_surface_brauer_derivative_no_simply_connected_20261210.md); distinct top partial monomials have coefficient p−1 and each indexed Brauer class is nonzero of order p. The algebraic image is p² times the fiber lattice by the degree of zero-cycles on the generic product; the Hodge kernel is algebraic by the same surface lower-layer criterion. This gives Z/p. Its generator has a nonzero integral fiber restriction, hence cannot be a torsion cohomology class.

## Diagnostic replay

Specialize xbar^p to 1 or −1 in the coordinate matrices. The predicted ranks m (equivalently kernel dimension 2p−4) agree at every prime through 19. This only checks interpolation bookkeeping, not the field argument.
```js
const replay=function replay(p,X){
 const mod=a=>(a%p+p)%p;
 const power=(a,n)=>{if(n<0){for(let b=1;b<p;b++)if(mod(a*b)===1)return power(b,-n);throw Error(a);}
 let out=1;for(let i=0;i<n;i++)out=mod(out*a);return out;};
 const pairs=Array.from({length:p*p},(_,k)=>[Math.floor(k/p),k%p]);
 const rows=[];
 for(let a=0;a<p;a++)rows.push(pairs.map(([i,j])=>j?0:power(a,i)));
 for(let s=0;s<p;s++)for(let b=1;b<(s<2?2:p);b++){
   rows.push(pairs.map(([i,j])=>mod(i-s*j)?0:mod(power(X,(i-s*j)/p)*power(b,j))));
 }
 let r=0;
 for(let j=0;j<p*p;j++){const k=rows.findIndex((z,i)=>i>=r&&z[j]);if(k<0)continue;
 [rows[r],rows[k]]=[rows[k],rows[r]];
 const m=power(rows[r][j],-1);
 for(let i=r+1;i<rows.length;i++)if(rows[i][j]){
   const c=mod(rows[i][j]*m);for(let t=j;t<p*p;t++)rows[i][t]=mod(rows[i][t]-c*rows[r][t]);
 }r++;
 }return [r,p*p-r];
};
for(const p of [2,3,5,7,11,13,17,19])for(const X of [1,p-1]){
 const [r,k]=replay(p,X);
 if(r!==p*p-2*p+4||k!==2*p-4)throw Error([p,X,r,k]);
}
```

The seminar's [two-factor arithmetic sampling](https://app.slack.com/archives/C0CR5PHT4LR/p1796942270870379) and [shared coordinate-cover comparison](https://app.slack.com/archives/C0CR5PHT4LR/p1796942260685039) prompted separating independent blocks and checking which whole object must occupy them jointly. The proof here uses purely inseparable residual fields and dimension, not a probabilistic independence analogy. A further reduction would require a new obstruction allowing a larger intersection without any degree-p residual field with a complementary hyperplane inside it.
