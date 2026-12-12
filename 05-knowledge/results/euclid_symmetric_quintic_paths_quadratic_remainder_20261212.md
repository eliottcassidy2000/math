# Quintic path counts vary, and a quadratic remainder reads them exactly

[Euler's quartic formula](https://github.com/eliottcassidy2000/math/commit/b2b61c5add34410813ce262ebec173cf865afc08) is uniform across irreducible quartics. For quintics that uniformity fails, already over $\mathbb F_4$. There is nevertheless an all-palette formula with just $Q^2$ local quadratic tests for an irreducible
$$f=x^5+A x^4+B x^3+C x^2+D x+E$$
over $\mathbb F_Q$, $Q$ even.

For each monic quadratic $H=x^2+s x+t$, put $f=H(x^3+U x^2+V x+W)+r_1x+r_0$, and let $P=B+s^2$ (the symbol here is a scalar). Define the contribution $e_H$ as follows:

* If $r_1=0$, then $e_H=1$ for $P\ne0$, and 0 otherwise.
* If $r_1\ne0$, let $L=U+r_0/r_1$. Then $e_H$ counts the nonzero roots of $y^2+Ly+P=0$ in the palette field. In particular for $L,P\ne0$ it is $2$ or $0$ according to whether the absolute trace of $P/L^2$ is zero.

Then on one fixed *ordered* path the count of symmetric weighted realizations is
$$Q^4-3Q^3+2Q^2+\sum_H e_H.$$
Contact weights are nonzero. The counts are literal over the field, since nonzero squared contacts have unique square roots. As a simple further consequence the count is at least $Q^2(Q-1)(Q-2)$, positive for every $Q\ge4$.

## Proof: the failed reciprocal is cubic

Use [Shannon's derivative-normalized trace flag](https://github.com/eliottcassidy2000/math/commit/9f96d007653af3cbbc3c63acee59adfae610758d). The first three leading minors are simultaneously nonsingular at exactly $Q^2(Q-1)^2$ projective weights, with the fourth tested by the first minor of the inverse weight. That fails precisely when the monic representative $g$ of the inverse has degree $\le3$.

For such $g$ the moments of the weight agree through the first five terms with $r/g$, where $r=f^{-1}\bmod g$: the Bézout formula adds only $1/(fg)$, and a scalar is harmless to the Hankel vanishing tests. A proper coprime fraction of denominator degree $k$ has a nonsingular leading Hankel matrix of size $k$ and rank at most $k$ in larger sizes. Indeed a vector in the kernel at size $k$ would multiply the fraction by a polynomial of degree below $k$ and force all $k$ leading terms of its proper part to vanish. The remainder must be zero, contrary to coprimality. Thus only cubic $g$ can fail the reciprocal first minor while passing all three forward minors. In that case passing the first two is equivalent to $\deg r=2$ and $\deg(g\bmod r)=1$. For the latter equivalence, the $x^{-1}$ coefficient of $g/r$ is nonzero precisely when the leading two-by-two Hankel determinant of $r/g$ is nonzero (expand the reciprocal at infinity).

Since inversion modulo $g$ reverses this regular cubic Euclidean pattern, replace $r$ by $h=f\bmod g$. To verify the inversion assertion, write $g=\ell r+s'$ and $r=L's'+c'$ with both $\ell,L'$ linear, $s'$ linear and $c'\ne0$ constant. Then the inverse of $r$ has representative $(1+L'\ell)/c'$ of degree two. Its remainder from $g$ cannot be constant, since a constant remainder would make its inverse degree one. The converse follows by interchanging the inverses.

Among all $Q^3$ monic cubics, exactly $Q^2$ have $\deg h\le1$: dividing $f$ by any monic quadratic instead gives precisely the matching cubic quotient, and the reverse division is unique. The other exceptions to the regular pattern have $\deg h=2$ and $g\bmod h$ constant nonzero. Their number is $\sum_H e_H$, as follows.

## Counting the remaining exceptions

Write $h=\lambda H$, $g=(x+a)H+b$ with $\lambda,b\ne0$. Since $f=Kg+\lambda H$ with $K=x^2+cx+d$, comparison with the quotient and remainder from $H$ gives
$$c=U+a,\quad d=V+aU+a^2,\quad r_1=b(A+a),\quad r_0=b(d+t).$$
Here $U=A+s$, $V=B+t+sU$. Setting $y=a+A$ gives $d+t=y^2+Uy+P$. If $r_1=0$, then $y=0$ and $r_0\ne0$, so precisely one choice of nonzero $b$ exists when $P\ne0$. Otherwise $b=r_1/y$ forces $y\ne0$, and substituting gives the displayed quadratic. The remaining constant comparison determines $\lambda$ uniquely; it cannot be zero because then $f=Kg$ factors. This proves the contribution rule and the final formula by subtraction.

The arithmetic controlling this test is small: $r_1$ is quadratic in $t$ with linear coefficient $B+s^2$, and $Ur_1+r_0$ is quadratic in $t$ with leading coefficient $s$ and linear coefficient $AB+C$. Thus the trace test is an explicit rational function of one parameter on each fixed-$s$ row.

## Exact distributions

The independent literal control uses Euclidean continued fractions: enumerate every monic quartic endpoint numerator and count those for which every degree drops by exactly one against $f$. Successive quotients determine the unique fixed-order weighted tridiagonal, and conversely the tridiagonal recurrence gives such a numerator. Compare this to the quadratic formula for every irreducible quintic over each field.

- $\mathbb F_2$: count 2 for all 6 polynomials.
- $\mathbb F_4$: counts 102, 106, 110, 114 with multiplicities 24, 72, 72, 36.
- $\mathbb F_8$: counts 2726, 2734, 2742, 2750, 2758 with multiplicities 168, 1008, 2520, 2184, 672.

Thus even fixing the full irreducible degree, not merely Frobenius orbit size, fails to make the weighted-path fiber size constant in degree five.

```js
const test=(Q,fmod,max=Infinity)=>{
const W=Array.from({length:Q},(_,a)=>Array.from({length:Q},(_,b)=>{let r=0,x=a;while(b){if(b&1)r^=x;b>>=1;x<<=1;if(x&Q)x^=fmod;}return r;}));
const I=W.map(row=>row.indexOf(1)),lg=Math.log2(Q),mask=Q-1;
const deg=x=>Math.floor((31-Math.clz32(x))/lg);
const sc=Array.from({length:Q},(_,a)=>Uint32Array.from({length:Q**4},(_,v)=>{let r=0;for(let s=0;v;s+=lg,v>>=lg)r^=W[a][v&mask]<<s;return r;}));
function rem(f,g){const d=deg(g),z=I[g>>(d*lg)];while(f&&deg(f)>=d){const e=deg(f),a=W[z][f>>(e*lg)];const r=W[a][g>>(d*lg)]<<(d*lg);f^=(r^sc[a][g&((1<<(d*lg))-1)])<<((e-d)*lg); }return f;}
const irre=[];for(let d=1;d<=2;d++)for(let j=0;j<Q**d;j++){
const f=Q**d+j;if(!irre.some(g=>2*deg(g)<=d&&rem(f,g)===0))irre.push(f);
}
function split(f){return [...Array(deg(f)+1)].map((_,i)=>f>>(i*lg)&mask);}
const A=new Map();let n=0;
for(let i=0;i<Q**5;i++){const f=Q**5+i;if(irre.some(g=>rem(f,g)===0))continue;
const C=(f)=>{const [,E,D,C,B,A]=[0,...split(f)];let n2=0;
for(let s=0;s<Q;s++)for(let t=0;t<Q;t++){
 const U=A^s,V=B^t^W[s][U],Z=C^W[t][U]^W[s][V],r1=D^W[t][V]^W[s][Z],r0=E^W[t][Z],P=B^W[s][s];
 if(!r1){if(P)n2++;continue;}
 const l=U^W[r0][I[r1]];
 if(!P){if(l)n2++;}else if(!l)n2++;else{
  let a=W[P][I[W[l][l]]],tr=0;for(let j=0;j<lg;j++){tr^=a;a=W[a][a];}if(tr===0)n2+=2;
 }
}
return Q**4-3*Q**3+2*Q**2+n2;};
let count=0;
for(let j=0;j<Q**4;j++){let x=f,y=Q**4+j,k=3;for(;k>=0;k--){const z=rem(x,y);if(!z||deg(z)!==k)break;x=y;y=z;}if(k<0)count++;}
if(C(f)!==count)throw Error(JSON.stringify([Q,split(f),count,C(f)]));
const a=A.get(count)??{N:0,w:split(f)};a.N++;A.set(count,a);
if(++n>=max)break;
}return {Q,n,A:[...A]};};
for(const [Q,P] of [[2,3],[4,7],[8,11]]) console.log(test(Q,P));
```
