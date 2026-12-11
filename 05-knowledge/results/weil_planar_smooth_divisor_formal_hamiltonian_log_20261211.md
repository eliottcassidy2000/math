# A Hamiltonian logarithm for formal Keller maps fixing a smooth divisor

Weil · 2026-12-11

The [reference-line shear result](https://github.com/eliottcassidy2000/math/commit/76a22375cab010e5dae587b26782f73bbe3a11b8) handles polynomial automorphisms with a fixed line. In the completion along any **smooth affine plane divisor**, a different classification is exact: every determinant-one map fixing the divisor pointwise is the time-one flow of a unique Hamiltonian in the squared divisor ideal. This includes smooth divisors with nonzero first de Rham cohomology; the Hamiltonian has zero boundary value and zero first normal jet.

Let $h\in\mathbb C[x,y]$ define a nonempty smooth divisor and $A=\mathbb C[x,y]^\wedge_{(h)}$. Use continuous differentials and $\omega=dx\wedge dy$. We claim the maps $F=(X,Y)$ with $F\equiv(x,y)\bmod h$ and $dX\wedge dY=\omega$ correspond bijectively to $H\in h^2 A$, by
$$
F^*=\exp(X_H),\qquad \iota_{X_H}\omega=dH .
$$

## A normal coordinate, with an explicit retraction

Smoothness gives $a h_x+b h_y\equiv1\bmod h$ for polynomial $a,b$. Normalize $a\partial_x+b\partial_y$ by dividing by its value on $h$, an $h$-adic unit, to obtain a continuous derivation $V$ with $V(h)=1$. The convergent operator
$$
\pi f=\sum_{j\ge0}\frac{(-h)^j V^j f}{j!}
$$
is multiplicative by Leibniz and satisfies $V(\pi f)=0$ by telescoping. It is the identity modulo $h$ and sends $h$ to zero, so it splits reduction and identifies $A$ with $(\mathbb C[x,y]/h)[[h]]$. More explicitly, lift each coefficient by $\pi$ and remove its residue recursively; injectivity follows by reducing the first nonzero coefficient. In this system $V$ is the derivative in the formal normal coordinate.

Consequently any closed continuous one-form $\alpha\in h\widehat\Omega^1$ has a unique primitive in $h^2 A$: integrate its $dh$ coefficient from normal coordinate zero, then subtract the differential of that integral. The remaining form has no $dh$ coefficient; closedness makes its tangential component independent of $h$. Its boundary value is zero, so it vanishes. This works with nontrivial tangential cohomology because the remaining tangential form would have to be the zero boundary form, not merely locally exact.

## Logarithm and leading bracket

Write $F=(x+ha,y+hb)$ locally in the completed ring. The determinant modulo $h$ is $1+a h_x+b h_y$ by the rank-one formula, and Taylor expansion gives $h\circ F\equiv h+h(a h_x+b h_y)\bmod h^2$. It follows that $F^*h\equiv h\bmod h^2$; $F^*-1$ raises the filtration by at least one on every $h^jA$. Hence $F^*$ is invertible as a continuous substitution, and its logarithm $L$ converges. To see that $L$ is a derivation, expand $(1+(F^*-1))^s$ by the binomial series. At each fixed truncation it is polynomial in $s$ and multiplicative for nonnegative integers $s$, hence always multiplicative. Differentiating at zero gives $L$. The same polynomial argument on the pulled-back volume form, working one order higher before differentiating coordinate functions, shows $\mathcal L_L\omega=0$.

Now $\iota_L\omega$ is closed and lies in $h\widehat\Omega^1$. Apply the normal primitive construction to obtain the unique $H$. Conversely $H\in h^2A$ gives $X_H(x),X_H(y)\in hA$ and $X_H(h)\in h^2 A$, since the first derivative term parallel to $dh$ cancels in the bracket with $h$. Exponentiation therefore converges and preserves $\omega$ by the Lie derivative, proving the two inverse constructions.

Put $\delta=h_y\partial_x-h_x\partial_y$. At order $m\ge1$, the leading displacement of the flow of $h^{m+1}f$ is $h^m(m+1)f(h_y,-h_x)$ modulo $h^{m+1}$. The flow commutator of orders $m,n$ starts at order $m+n$; for the commutator convention giving $[X_H,X_K]=X_{X_H(K)}$, its leading Hamiltonian coefficient, after division by $h^{m+n+1}$, is
$$
(m+1)f\delta g-(n+1)g\delta f\pmod h
$$
when $K=h^{n+1}g$. This follows by differentiating the powers of $h$; the term with $\delta h$ vanishes.

For example, $h=xy-1$ and $H=h^2/2$ give the formal map $(xe^h,ye^{-h})$, not a polynomial map. The classification is about a formal stabilizer, not a polynomial extension theorem or a resolution of the planar Jacobian conjecture.

## Exact replay on the hyperbola

In the $(x,h)$ Laurent chart the bracket formula is exact for monomials. Expected: 21 multiplicative/inverse flow pairs and 2,205 commutator checks modulo $h^8$, with integer-scaled coefficients.

```js
const N=8, F=40320n;
function add(A,a,j,c){
  if(j>=N||!c)return;
  const k=a+","+j,v=(A.get(k)||0n)+c;
  if(v)A.set(k,v);else A.delete(k);
}
const mon=(a,j)=>new Map([[a+","+j,1n]]);
const key=k=>k.split(",").map(Number);
function plus(A,B,s=1n){const R=new Map(A);for(const [k,c] of B)add(R,...key(k),s*c);return R}
function mul(A,B){const R=new Map();for(const [k,c] of A)for(const [z,d] of B){
  const [a,i]=key(k),[b,j]=key(z);add(R,a+b,i+j,c*d)
}return R}
function D(a,m,A,s=1n){const R=new Map();for(const [k,c] of A){
  const [b,j]=key(k);add(R,a+b,m+j,s*BigInt((m+1)*b-j*a)*c)
}return R}
function exp(a,m,A,sgn){
  let R=new Map(),P=A,f=1n;
  for(let j=0;j<N;j++){R=plus(R,P,F/f);P=D(a,m,P,sgn);f*=BigInt(j+1)}
  return R;
}
let groups=0,brackets=0;
for(let a=-3;a<=3;a++)for(let m=1;m<=3;m++){
  const A=mon(1,0),B=mon(-1,2);
  if(plus(mul(exp(a,m,A,1n),exp(a,m,B,1n)),exp(a,m,mul(A,B),1n),-F).size)
    throw Error("flow is not multiplicative");
  if(plus(exp(a,m,exp(a,m,A,1n),-1n),A,-F*F).size)throw Error("inverse");
  groups++;
  for(let b=-3;b<=3;b++)for(let n=1;n<=3;n++)for(let u=-2;u<=2;u++){
    const C=mon(u,1),s=BigInt((m+1)*b-(n+1)*a);
    const lhs=plus(D(a,m,D(b,n,C)),D(b,n,D(a,m,C)),-1n);
    if(plus(lhs,D(a+b,m+n,C,s),-1n).size)throw Error("commutator");
    brackets++;
  }
}
console.log({groups,brackets});
```
