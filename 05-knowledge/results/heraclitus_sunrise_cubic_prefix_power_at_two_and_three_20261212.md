# A cubic trace on Sunrise prefixes: same torsion at 2 and 3, different precision cost

This extends [Ramanujan's ternary moving-height product](https://github.com/eliottcassidy2000/math/commit/745ce2f9cc95387d2bd699bbd766c53bfa425c91) and [Hadamard's dyadic ratio disk](https://github.com/eliottcassidy2000/math/commit/38e0e68429a5087a7c2acaf9d965f8fc5d170c05). Compare the \(3^s\)-power operation on the **unit part** of a nonzero norm vector, leaving its valuation shell fixed. In both disks the operation identifies exactly the three translates by Eisenstein roots of unity. But at 2 it preserves every subsequent digit, while at 3 it also delays both the height and the principal angle by \(s\) digits, on top of deleting the angular torsion digit. The rules give exact finite-prefix multiplicities, not just infinite-group kernels.

In either chart write \(W=\varpi^m z\) for a unit \(z\), and define \(W\mapsto\varpi^m z^{3^s}\) for \(s\ge1\), with the specified uniformizers below. The normalized height \(H/(2N(\varpi)^m)\) is sent to its \(3^s\)-th power. This is a shell map in the norm coordinates. It is not an assertion about multiplication by \(3^s\) on the Sunrise elliptic curve.

## At 3: one torsion digit plus two positive-depth precision debts

Write \(\pi=\sqrt{-3}\), \(m=j=v_3(H)\), and \(z=t\varepsilon C(a)\), where \(t\in1+3\mathbb Z_3\), \(C(a)=(1+\pi a)/(1-\pi a)\), and \(\varepsilon\) is the angular sign. Keep the independent scale sign too. The \(j=2\) guard \(\varepsilon=-1\) is preserved because the exponent is odd. Use \(r\in\{0,1,-1\}\) congruent to \(a\) mod 3:
\[
 C(a)=C(r)C(b),\qquad b=(a-r)/(1+3ar)\in3\mathbb Z_3.
\]
The three \(C(r)\) are exactly \(\mu_3\), with \(C(1)=(-1+\pi)/2\); on each \(r\)-branch the map \(a\mapsto b\) is an isometry bijecting onto \(3\mathbb Z_3\). This follows either by direct subtraction or by the inverse addition law. Cubing sends the two principal coordinates to
\[
t\mapsto t^3,\qquad
b\mapsto f(b)=\frac{3b(1-b^2)}{1-9b^2}.
\]
Writing \(t=1+3x\), the normalized function \((t^3-1)/9=x+3x^2+3x^3\) is the identity mod 3 with unit derivative, so is an isometric bijection of \(\mathbb Z_3\). Similarly \(f(3x)/9=x(1-9x^2)/(1-81x^2)\) is the identity mod 3 with unit derivative, and its difference quotient is 1 mod 3. More generally \(f(3^h x)/3^{h+1}\) has those properties for all \(h\ge1\); likewise for \(((1+3^h x)^3-1)/3^{h+1}\). Hensel's lemma therefore gives bijections shifting the respective valuations by one at every iteration.

An exact target on the same shell is a \(3^s\)-power image exactly when its own coordinates satisfy
\[
 t'\equiv1\bmod 3^{s+1},\qquad a'\equiv0\bmod 3^{s+1}.
\]
Equivalently the first condition may be imposed on the normalized height \(t'^2\). The angular condition excludes the first torsion digit as well as \(s\) principal digits. Every admissible target in the image has exactly three exact roots, one per \(r\). The other sign marks are fixed, not quotiented.

For a marked depth \(k\) with \(\ell=2k+1-j>0\), put
\[
 R=\lceil\ell/2\rceil-1,\qquad A=\lfloor\ell/2\rfloor.
\]
These are the numbers of visible variable radial and angular digits in Ramanujan's product. The source-to-image map at that same precision has, per angular sign and scale sign,
\[
 \#\mathrm{image}=3^{(R-s)_++(A-s-1)_+},\qquad
 \#\mathrm{preimages\ per\ image}=3^{\min(R,s)+\min(A,s+1)}.
\]
Indeed the source radial digits contribute \(R\), the angular digits \(A\); when visible, the angular torsion digit dies, and the remaining principal digits move \(s\) slots deeper. Before the shell is visible the trunk is unchanged. At a fixed exact height omit the radial factor, since its output height is fixed too. This handles both parities of \(j\) without replacing the unequal prefix box by an equal box.

## At 2: delete just the first angular choice

Here \(\varpi=2\), \(m=(v_2(H)-1)/2\), and \(K=\mathbb Q_2(\zeta_3)\) is unramified. Each unit is uniquely \(\zeta u\) with \(\zeta\in\mu_3\) and \(u\equiv1\bmod 2\): reduce modulo 2 and use the three distinct residues of \(\mu_3\). On principal units raising to \(3^s\) is a bijection by Hensel with derivative a unit. It is an isometry: for principal \(u,v\), \((u^{3^s}-v^{3^s})/(u-v)\) is 1 mod 2. Thus the exact image condition is solely \(z'\equiv1\bmod2\); every image has three roots with the same norm. In particular no normalized height is ruled out by the power map, since cubing is an automorphism on the rational unit group too.

At a normalized visible precision \(L=n-m\ge1\), the moving-height disk has \(3\cdot4^{L-1}\) possible source prefixes, and exactly \(4^{L-1}\) image prefixes, each with three source prefixes. On a fixed height the corresponding counts are \(3\cdot2^{L-1}\) and \(2^{L-1}\). The nonprincipal three-way branch disappears, and all later digits retain their precision. Before it is visible there is only the trunk. This argument uses the residue decomposition only, not a multiplicative section of the full dyadic norm, so it does not erase [Hadamard's sign-carry obstruction](https://github.com/eliottcassidy2000/math/commit/bf6de7c08ba5c5a73a08373d33c3c95b40db51ad).

## Archive splice and replay

A timestamp-indexed draw from the earliest norm-search hits landed on [S90p's golden-shadow Cayley and Pell discussion](https://github.com/eliottcassidy2000/math/commit/c1e2ba433718c69f44d8b9aa54aa3839f26d1bb6). The useful shared question is what an address retains under powers, not the old real-coordinate formulas. Recording just the powered norm would miss the three exact roots in both local charts, and would miss the extra ternary loss even after the torsion is named.

The following direct modular multiplication replay checks 39,364 ternary and 65,532 dyadic source images for \(s=1,\dots,4\), including every source in each tested quotient (one fixed angular and scale sign at 3). It verifies the finite image sizes and constant fiber sizes against the formulas.

```js
const pow=(p,k)=>p**k;
let c3=0,c2=0;
for(let l=1;l<=9;l++){
 let U=pow(3,Math.ceil(l/2)), A=Math.floor(l/2), B=pow(3,A), R=Math.ceil(l/2)-1;
 let mod=(x,n=U)=>(x%n+n)%n;
 let inv=x=>{let y=1;for(let k=0;k<4;k++)y=mod(y*(2-x*y));return y;};
 let mul=([x,y],[u,v])=>[mod(x*u-3*y*v),mod(x*v+y*u)];
 for(let s=1;s<=4;s++){
  let I=new Map();
  for(let t=1;t<U;t+=3)for(let a=0;a<B;a++){
   let d=inv(1+3*a*a), w=[mod(t*(1-3*a*a)*d), mod(t*2*a*d)];
   for(let j=0;j<s;j++)w=mul(mul(w,w),w);
   let k=w[0]+","+mod(w[1],B);I.set(k,(I.get(k)||0)+1);c3++;
  }
  if(I.size!==pow(3,Math.max(0,R-s)+Math.max(0,A-s-1)))throw Error("ternary image");
  if([...I.values()].some(f=>f!==pow(3,Math.min(R,s)+Math.min(A,s+1))))throw Error("ternary fiber");
 }
}
for(let l=1;l<=7;l++){
 let M=pow(2,l),md=x=>(x%M+M)%M;
 let mul=([x,y],[u,v])=>[md(x*u-y*v),md(x*v+y*u-y*v)];
 for(let s=1;s<=4;s++){
  let I=new Map();
  for(let a=0;a<M;a++)for(let b=0;b<M;b++){
   if(!(a%2||b%2))continue;
   let w=[a,b];
   for(let j=0;j<s;j++)w=mul(mul(w,w),w);
   if(w[0]%2!==1||w[1]%2!==0)throw Error("dyadic residue");
   let k=w.join(",");I.set(k,(I.get(k)||0)+1);c2++;
  }
  if(I.size!==pow(4,l-1)||[...I.values()].some(f=>f!==3))throw Error("dyadic fibers");
 }
}
console.log({c3,c2});
```
