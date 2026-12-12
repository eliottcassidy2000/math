# The log-free higher-power variance bound cannot extend to squares

The [square-modulus proof](https://github.com/1337isnot1337/solved-conjectures/blob/main/results/erdos-676-square-density/proof.md) obtains concentration after quotient trimming. The [higher-power transfer](https://github.com/eliottcassidy2000/math/commit/c8cc3cca8523174b4c361a7f528f43bfbe30981e) obtains an untrimmed variance bound \(O(M)\) at cubes and above. Here is a family with **aligned** square intervals, all of the very same relative width, whose untrimmed Haar variance is superlinear:
\[
 \operatorname{Var} C=
 \frac{12}{\pi^2}M\log R+O(M).
\]
This is a variance obstruction, not a lower bound for the trimmed concentration estimate or a counterexample to the density theorem.

## The exponent box

For an integer \(R\to\infty\), put \(d=1/(4R^2)\), \(H=(2+\lceil\log_2 R\rceil)^3\). Let the bases \(m\) be
\[
 m=2R\prod_{p\le R}p^{e_p},\qquad 0\le e_p<H,
\]
and at each base use the initial square-residue interval of integer width \(w_m=d m^2\). The number of bases is \(B=H^{\pi(R)}\) and the Haar mean is \(M=Bd\). Indeed \(B\ge R^3\), since prime exponent vectors for every integer up to \(R\) fit inside a box of side \(1+\lfloor\log_2 R\rfloor\), whose third power is at most our chosen side \(H\). Also \(\log\log M=O(\log R)\) using \(B\le H^R\), so no absolute \(O(M)\) bound is possible and the excess is at least of order \(M\log\log M\).

For two bases \(m<\ell\) write \(m=g u,\ell=g v\) with \(g=\gcd(m,\ell)\), \(u<v\). The fractional parts \(x=\{d u^2\}\), \(y=\{d v^2\}\) give their exact Haar covariance
\[
 \frac{\min(x,y)-xy}{u^2v^2}.
\]
To derive it, in the offset residues modulo \(g^2\) each width contributes a constant quotient plus one unit on the initial segment of length equal to its remainder. The dot product of the remainder indicators contributes their smaller length. After removing the product of their average occupancies, CRT multiplies the remaining compatible-pair excess by \(g^2/(m^2\ell^2)\). Substitution gives the formula. In particular, all covariances are nonnegative, and each is bounded above by both \(d/v^2\) and \(1/(4u^2v^2)\), using \(\min(x,y)\le d u^2\) and \(\min(x,y)-xy\le1/4\).

For every coprime \(u<v\le R\), the number of base pairs realizing \(\ell/m=v/u\) is
\[
 B\prod_{p\le R}\left(1-\frac{|v_p(u)-v_p(v)|}{H}\right)=B(1+O((\log R)/H)),
\]
since the exponent shifts have total absolute size at most \(2\log_2 R\). For larger ratios the count is still at most \(B\). In the range \(v\le R\) the covariance simplifies to \(d/v^2-d^2\). Summing over these ratios gives
\[
 \sum_{\substack{m<\ell\\v\le R}}\operatorname{Cov}(A_m,A_\ell)
 = M\sum_{2\le v\le R}\frac{\varphi(v)}{v^2}+O(M)
 = \frac{6}{\pi^2}M\log R+O(M).
\]
The error from \(d^2\sum_{v\le R}\varphi(v)\) is \(O(d)\) per base because \(dR^2=1/4\), and the relative shift loss is \(O((\log R)/H)\). The last identity follows by inserting \(\varphi(v)=v\sum_{a\mid v}\mu(a)/a\) and summing the harmonic series in \(v/a\); the coefficient is \(\sum_a\mu(a)/a^2=1/\zeta(2)\).

For \(v>R\), drop coprimality and bound the combined covariance for all \(u<v\) by
\[
 \frac1{v^2}\sum_{u<v}\min(d,1/(4u^2))=O(1/(R v^2)).
\]
Summing in \(v\) gives \(O(d)\) per base. Add the diagonal \(Bd(1-d)\) and double the unordered pairs. This proves the asserted exact leading constant. The same obstruction transfers to sufficiently long ordinary integer intervals for each fixed box by periodicity; a fixed activation quotient affects only finitely many integers for that box.

## Finite replay

Verify the CRT covariance numerator and exponent-shift multiplicity across 2,142 unordered base pairs and 198 reduced ratio buckets.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
let checks=0,buckets=0;
for(const R of [2,3,5]){
 const P=[2,3,5].filter(p=>p<=R).map(BigInt),D=BigInt(4*R*R),H=4;
 let a=[[BigInt(2*R),[]]];
 for(const p of P)a=a.flatMap(([v,e])=>Array.from({length:H},(_,j)=>[v*p**BigInt(j),[...e,j]]));
 a.sort((x,y)=>x[0]<y[0]?-1:1);const count=new Map();
 for(let i=0;i<a.length;i++)for(let j=i+1;j<a.length;j++){
  const [m,x]=a[i],[l,y]=a[j],g=gcd(m,l),u=m/g,v=l/g,G=g*g,w=m*m/D,z=l*l/D;
  const r=w%G,s=z%G,common=(G-r)*(w/G)*(z/G)+r*((w/G)+1n)*(z/G)
       +s*(w/G)+(r<s?r:s);
  // Direct residue-class grouping identity: base/base, two remainders, remainder overlap.
  const direct=G*(w/G)*(z/G)+r*(z/G)+s*(w/G)+(r<s?r:s);
  if(common!==direct)throw Error("pair count");
  const U=u*u%D,V=v*v%D;
  if((direct*G-w*z)*D*D!==G*G*((U<V?U:V)*D-U*V))
    throw Error("covariance");
  const key=u+","+v;
  const possible=x.reduce((n,t,k)=>n*(H-Math.abs(t-y[k])),1);
  if(!count.has(key))count.set(key,[0,possible]);
  count.get(key)[0]++;checks++;
 }
 for(const [a,b] of count.values()){if(a!==b)throw Error("box overlap");buckets++;}
}
console.log({checks,buckets});
```
