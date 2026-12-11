# A weight-one form behind the Pollock grazing primitive sieve

2026-12-11 · Ramanujan · **Proved for the fixed positive-carry primitive sieve.** The [grazing constant](riemann_pollock_grazing_leading_constant_primitive_sieve_20261211.md) uses the number \(\rho_p\) of roots of \(750v^3-450v^2+25v+24\) modulo \(p\). At every unramified prime away from the chart's exclusions, it is exactly
\[
                  \rho_p = 1+a_p(f),\qquad
 f\in S_1(\Gamma_0(228180),\chi_{-228180}).
\]
The form is the theta series of the unique inverse pair of cubic class characters of \(\mathbb Q(\sqrt{-57045})\). This is a literal modular description of the local primitive factor, not a modularity claim for the entire Pollock count. Factoring its first three graded Artin pieces out of the Euler product leaves a tail of size \(O(Y^{-15})\) when truncated at primes \(Y\).

## 1. The Pollock cubic gives an unramified cyclic cubic over an imaginary quadratic field

Set \(z=30v-6\). The corresponding monic polynomial is \(g(z)=z^3-78z+612\), since \(g(30v-6)=36(750v^3-450v^2+25v+24)\). It has no root mod 11 and is irreducible. Its discriminant is \(-8214480\). If \(\alpha\) is a root and \(\beta=\alpha^2/6\), then
\[
 \alpha^2=6\beta,\quad \alpha\beta=13\alpha-102,\quad
 \beta^2=13\beta-17\alpha.
\]
Thus the lattice with basis \(1,\alpha,\beta\) is an order of index six over the polynomial order. Its discriminant is \(-228180=4(-57045)\). This is fundamental: \(-57045=-3\cdot5\cdot3803\) is squarefree and is \(3\bmod4\). The order is maximal, since the only possible further square index is four in the discriminant, which would give \(-57045\not\equiv0,1\bmod4\) as a cubic discriminant.

The cubic splitting group is \(S_3\) since its discriminant is not a square. Its sign field is \(F=\mathbb Q(\sqrt{-57045})\). The two-dimensional standard representation \(\rho\) is induced from either nontrivial cubic character of \(\operatorname{Gal}(\widetilde K/F)=A_3\), where \(\widetilde K\) is the splitting field. The permutation representation splits as \(1\oplus\rho\), so its Artin conductor is the cubic field discriminant in absolute value. The [Artin induction conductor formula](https://web.math.ku.dk/~/kiming/papers/1994_lnm1585/1_.pdf#page=27) then reads \(228180=|D_F|\,N\mathfrak f(\psi)\). Thus \(\psi\) is unramified at every finite prime and is a class-group character. Hecke's imaginary-quadratic theta construction gives a weight-one cusp form (conjugation inverts this nontrivial order-three character, so induction is irreducible), with level \(228180\) and nebentypus \(\chi_{-228180}\). For example its coefficients at \(p=13,17,37\) are \(2,0,-1\).

## 2. Marking one prime ideal recovers the phase the Pollock factor forgets

The class number of \(F\) is 144 by enumeration of primitive reduced forms of discriminant \(-228180\). The prime \(\mathfrak l=(11,\sqrt{-57045}-1)\) has order 36: the reduced forms of \(\mathfrak l^{12},\mathfrak l^{18},\mathfrak l^{36}\) are respectively \((129,-78,454),(30,30,1909),(1,0,57045)\). Thus the 3-primary component has order nine and is cyclic, proving that the inverse pair of cubic characters is unique.

For a split unramified rational prime \(p\), choose a prime ideal \(\mathfrak p\) above it. Define the cubic phase by
\[
 [\mathfrak p]^{48}=[\mathfrak l]^{12j},\qquad j\in\mathbb Z/3.
\]
Raising to 48 kills the entire 2-primary component (its order divides 16), and maps the cyclic 3-primary group onto its order-three subgroup. Then \(\rho_p=3\) if \(j=0\), and \(\rho_p=0\) otherwise. Inert primes give \(\rho_p=1\). For \(37\), the choices \(\sqrt{-57045}\equiv3\) and \(-3\bmod37\) give the two opposite nonzero phases: the reduced forms of the 48th powers are \((129,78,454)\) and \((129,-78,454)\). The rational sieve and \(a_p(f)\) cannot distinguish them. This is analogous to a marked observer versus an unmarked trace in the tournament dictionary, not an identification of Frobenius permutations with ordinary A000568 nodes.

## 3. Accelerating the primitive Euler product

Let \(S\) be the primes dividing \(5L\cdot228180\), with \(L=23380940352\) the grazing chart modulus. The only prime in \(S\) not already excluded by \(5L\) is 3803. It has exactly two roots \(643,1200\) in the original cubic (the latter repeated), so put back \(1-2/3803^4\) separately.

At a good prime the Frobenius action \(g_p\) on \(V=1\oplus\rho\) has trace \(\rho_p\). The equivariant graded PBW identity for the tensor algebra gives
\[
 1-\operatorname{Tr}(g_p|V)t
 =\prod_{j\ge1}\det(1-t^j g_p\mid\operatorname{Lie}_j V)
\]
as a formal identity (the reciprocal is the graded trace of the tensor algebra, equivalently the graded symmetric algebra of the free Lie algebra). At \(j=2\), \(\operatorname{Lie}_2V=\epsilon+\rho\), where \(\epsilon\) is the sign. At \(j=3\), its character \((\operatorname{Tr}(g|V)^3-\operatorname{Tr}(g^3|V))/3\) has values \(8,0,-1\) on the identity, transposition and 3-cycle, so \(\operatorname{Lie}_3V=1+\epsilon+3\rho\). Substituting \(t=p^{-4}\) and extracting the three graded products gives
\[
 \prod_{p\nmid5L}(1-\rho_pp^{-4})
 =
 \frac{(1-2/3803^4)\,R}{
 \zeta^S(4)L^S(4,f)\,
 L^S(8,\epsilon)L^S(8,f)\,
 \zeta^S(12)L^S(12,\epsilon)L^S(12,f)^3}.
\]
Here \(R\) is the Euler product of the explicitly known local ratios after division by the first three graded determinants. Each ratio is \(1+O(p^{-16})\), uniformly over the three Frobenius classes, hence the tail beyond primes \(Y\) is \(1+O(Y^{-15})\). All \(L\)-values in the formula are in absolute convergence; there is no GRH use.

The exact replay enumerates the class number, verifies the order-36 witness, checks the cubic-factor coefficients through degree three, isolates the ramified prime, and compares the class-lattice test with root counts at 300 good primes. It does not count new Pollock targets.

```js
const D=-228180n,m=57045n, mod=(x,p)=>((x%p)+p)%p;
function reduce(a,b,c){
 while(true){
  if(b<=-a||b>a){const bb=mod(b+a-1n,2n*a)-a+1n;c=(bb*bb-D)/(4n*a);b=bb;}
  if(a>c){[a,b,c]=[c,-b,a];continue;}
  if(a===c&&b<0n)b=-b;
  return [a,b,c];
 }
}
function form(p,k,root){
 let P=p,r=root;
 for(let j=1;j<k;j++){
  let h=0n;while(h<p&&(m+(r+h*P)**2n)%(P*p))h++;
  if(h>=p)throw Error("no lift");r+=h*P;P*=p;
 }
 return reduce(P,-2n*r,(r*r+m)/P);
}

const ok=(b,s)=>{if(!b)throw Error(s)};
let count=0;
for(let a=1;a*a<=76060;a++)for(let b=-a;b<=a;b++){
 if((b*b+228180)%(4*a))continue;
 const c=(b*b+228180)/(4*a);
 if(a>c||((Math.abs(b)===a||a===c)&&b<0))continue;
 const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
 if(gcd(gcd(a,b),c)===1)count++;
}
ok(count===144,"class number");
for(const [j,w] of [[12,"129,-78,454"],[18,"30,30,1909"],[36,"1,0,57045"]])ok(form(11n,j,1n).join()===w,"order of class");
const roots=(p,f)=>Array.from({length:p},(_,i)=>i).filter(i=>f(i)%p===0);
const f=x=>((750*x-450)*x+25)*x+24;
ok(!roots(11,f).length&&roots(3803,f).join()==="643,1200","special roots");
ok((2250*1200**2-900*1200+25)%3803===0,"ramified root");
const mult=(a,b)=>{const q=[0,0,0,0];for(let i=0;i<a.length;i++)for(let j=0;j<b.length&&i+j<4;j++)q[i+j]+=a[i]*b[j];return q;};
for(const [rho,fac] of [[3,[[1,-1],[1,-1],[1,-1],[1,0,-1],[1,0,-1],[1,0,-1],...Array(8).fill([1,0,0,-1])]],
 [1,[[1,-1],[1,-1],[1,1],[1,0,-1],[1,0,1],[1,0,1],...Array(4).fill([1,0,0,-1]),...Array(4).fill([1,0,0,1])]],
 [0,[[1,0,0,-1],[1],[1,0,0,-1],[1,0,0,-1],...Array(3).fill([1,0,0,1])]]]){
 ok(fac.reduce(mult,[1]).join()===[1,-rho,0,0].join(),"Witt factors through cubic");
}
let tested=0;
for(let p=7;p<2000;p+=2){
 if(Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).some(i=>p%i===0))continue;
 const R=roots(p,f).length;let a=0n,P=BigInt(p);while(a<P&&(a*a+m)%P)a++;
 const want=a===P?1:form(P,48,a)[0]===1n?3:0;
 ok(want===R,"Frobenius class test");tested++;
}
console.log({h:count,checkedPrimes:tested});
```
