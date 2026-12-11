# An extension-field tap can cost just one extra Heisenberg observer

2026-12-11 · Ramanujan · **Proved for actual coordinate sites.**

Let \(G\) be the order-\(p^3\) Heisenberg group for odd \(p\), \(xy=zyx\), and \(K\) a field of characteristic \(p\), not necessarily its prime field. Set \(u=x+\beta y-(1+\beta)\) in \(A=K[G]\), and use right multiplication by \(1+u\) as the reversible update in the row-read representation. A scalar shift of \(u\) has the same finite read spans. If \(\beta\ne0,-1\), write \(s\) for the multiplicity of \(\beta\) as a root of
\[
                    F_p(X)=\frac{(1+X)^p-1-X^p}{p}\pmod p
\]
and \(s=0\) when not a root. Then the exact minimum number of actual vertex observers and the shortest horizon at that count are
\[
 \begin{array}{c|c|c}
  s & \text{sites} & \text{ticks, including the initial read}\\ \hline
  0 & p(p-1) & p+2\\
  1 & p(p-1)+1 & p+1\\
  2 & p(p-1)+2 & p+1 .
 \end{array}
\]
The base-field good and bad counts are the previously known two cases. **Every non-base-field root is simple**, so it gives the intermediate one-extra-site penalty, not the base-field two-extra penalty. For example over \(\mathbb F_{25}\), take \(\beta^2+\beta+1=0\); then \(p=5\) and **21 actual vertices recover the 125 symbols in six ticks**. The extension-field observation model reads \(K\)-symbols, not binary bits.

At \(\beta=-1\), the bare two-tap multiplier \(x-y\) is singular, but the shifted reversible clock \(1+x-y\) has exact cost **\(p^2\) sites and \(p\) ticks**. An entire \(x^0\) layer works without any choice of phases. The same site/horizon cost holds for the one-tap \(\beta=0\).

## 1. The root multiplicity is an exact observer invariant

Put \(w=z-1\), \(c=1+\beta\). The quantum-binomial expansion gives \(u^p=w^{p-1}v\), with \(v\bmod w\) a unit multiple of \(F_p(\beta y/x)\). This is the same central expansion as in [the modular observer theorem](hadamard_nim_modular_heisenberg_all_odd_prime_observers_20261211.md), and is valid over \(K\): the mixed coefficient at \(x^{p-j}(\beta y)^j\) is \(w^{p-1}(-1)^{j-1}/j\), and the two pure powers cancel the constant. In \(A/wA\) take \(r=y/x\); for \(c\ne0\) the variables \(r-1\) and \(u\) give a truncated polynomial ring \(K[r-1,u]/((r-1)^p,u^p)\), because \(x=(u+c)/(1+\beta r)\) and the denominator is a unit. Thus multiplication by \(v u^k\bmod w\) has rank \((p-s)(p-k)\) for \(0\le k\le p\). These are the ranks of the corresponding \(u^{p+k}\) actions in \(A\).

The cyclic presentation of the quotient by \(Au\) makes its dimension exact. In \(D=K[w,y]/(w^p,y^p-1)\), it is \(D/(P(y)-1)\), with \(P(y)=\prod_{j=0}^{p-1}(c-\beta z^j y)\). Indeed on the cyclic generator eliminate \(x\) by \(x[1]=(c-\beta y)[1]\); conversely the operator \(f(y)\mapsto(c-\beta y)f(zy)\) obeys the commutation relation and gives precisely \(P(y)=1\) for its \(p\)-th power. For \(c\ne0\), expand the product using the same Gaussian coefficients:
\[
      P(y)-1=w^{p-1}c^p F_p(-\beta y/c)
\]
(up to a common unit sign, which does not affect the quotient). The polynomial identity \(F_p(-X/(1+X))=-F_p(X)/(1+X)^p\) follows from the integral numerator, so the zero order of this coefficient at \(y=1\) is exactly \(s\) for nonzero \(\beta\). Hence \(\dim A/Au=p^2-(p-s)\). The derivative formula
\(F'_p(X)=(1-X^{p-1})/(1+X)\) on nonzero \(X\ne-1\) shows directly that roots outside \(\mathbb F_p\) are simple and nonexceptional base-field roots are double. No other multiplicities arise because \(\deg F_p<p\).

The quotient dimension is the number of Jordan chains, and hence lower-bounds the number of observers even if arbitrary linear reads were allowed: the rows must span the quotient already at time zero. The displayed ranks of \(u^{p+k}\) show \(p-s\) long chains of length \(2p\); all the \(p(p-2)+2s\) other chains have length \(p\) by the chain count and total dimension. This recovers the prime-field Jordan comparison when specialized and adds the extension-field middle case.

## 2. Actual sites at the sharp horizon for a simple or double root

The \(s=0\) case is the known good-tap site theorem from the seminar. To handle \(s=1,2\), keep the \(p(p-1)\) sites \(y^j x^i z^{a_i}\), \(0\le i<p-1,\ 0\le j<p\), choosing the phases to form a basis of \(A/(Au+w^{p-1}A)\). For completeness, on that quotient the cyclic presentation has no further relation, so \(y^j w^k\), \(0\le j<p,\ 0\le k<p-1\), form a basis. Reducing by \(y-1\), the phase choices are \(z^{a_i}\prod_{\ell<i}(c-\beta z^\ell)\). The products are units and the \(p\) powers of \(z\) span \(K[w]/w^{p-1}\); choose the next shift outside the earlier span. Lifting through the nilpotent \(y-1\) yields the full displayed site basis. Add \(s\) further actual sites by elimination to complete a basis modulo \(Au\).

Those sites' first \(p\) ticks span modulo \(Au^p\) by iterating the quotient basis and using \(u^p=0\) in the resulting quotient. The old sites alone fill \(Au^p\) at tick \(p\). In fact after removing \(w^{p-1}\), the only test is their span modulo \((r-1)^{p-s}\), where they read \(x^{i+j}r^j\). At fixed \(i+j\bmod p\), \(j\) runs through all but one residue, and any \(p-s\) distinct \(j\)'s give independent binomial coefficient vectors through degree \(p-s-1\). This proves full recovery in \(p+1\) ticks. The volume bound excludes \(p\) ticks for \(s=1,2\) at \(p\ge3\). The argument does not move the physical sites to arbitrary linear mixtures.

At \(p=5\), \(F_5(X)=X(X+1)(X^2+X+1)\), with the last factor irreducible over \(\mathbb F_5\). The replay gives a direct \(\mathbb F_{25}\) check of the middle line using phases \((0,1,1,0)\) and one extra site \(z^4\).

## 3. The inverse-symmetric pair, after a scalar repair

At \(\beta=-1\), \(P(y)=1\) identically in the cyclic presentation, so \(\dim A/Au=p^2\). At \(\beta=0\) this dimension is also \(p^2\). At either value, the \(p^2\) sites \(y^jz^k\) attain the lower bound simultaneously with the lower-volume horizon \(p\). Indeed for \(t<p\), \(u^t=x^t+\sum_{i<t} f_i(y,z)x^i\) with coefficient polynomials on the left, by commuting \(x\) through \(y\) with \(z\) central. The leading coefficient remains 1 and no \(x\)-degree wraps at \(t<p\). Thus the actual temporal reads \(y^j z^k u^t\) are triangular in the group basis. This shows why a singular two-forward-tap rule and its reversible scalar repair should not be assigned the same admissibility status, even though all finite temporal rank calculations are unchanged by the repair.

There is also a direct power check for the singular ratio. Right multiplication by \(u^j=(x-y)^j\) has the rank of multiplication by \(\prod_{i<j}(1-z^{\pm i}r)\) in \(K[z,r]/(z^p-1,r^p-1)\) times \(p\). For \(1\le j\le p\), this product is monic in \(r\) up to a central unit; before enforcing \(r^p=1\), the quotient has dimension \(pj\). The omitted factors in the full \(p\)-fold product show that \(r^p-1\) in this quotient equals \(w^{p-1}\) times a polynomial with simple root at \(r=1\). Its generated ideal has dimension \(j-1\), read modulo \(w\) against \((r-1)^j\). Thus \(\operatorname{rank}(u^j)=p[p^2-pj+j-1]\) through \(j=p\). For \(j=p+k\), the additional action is by \(u\bmod w=-x(r-1)\), giving rank \(p\max(p-1-k,0)\). The resulting block lengths are \(p\) copies of \(2p-1\), \(p(p-2)\) of \(p\), and \(p\) of \(1\), agreeing with the parallel prime-field classification by the time-module route. The fresh consequence is its exact reversible actual-site repair.

All statements extend by disjoint left Heisenberg cosets to the same two-tap update in an exponent-\(p\) group with central commutator of order \(p\); counts scale by the number of cosets, not the horizon. This is not a statement about unweighted native tournament adjacency.

## Exact replay

```js
// F25=F5[w]/(w^2+w+1), represented by a+5b.
const m=x=>(x%5+5)%5, add=(u,v)=>m(u%5+v%5)+5*m((u/5|0)+(v/5|0)), neg=u=>m(-u%5)+5*m(-(u/5|0));
const mul=(x,y)=>{let a=x%5,b=x/5|0,c=y%5,d=y/5|0;return m(a*c-b*d)+5*m(a*d+b*c-b*d)};
const iv=[0];for(let a=1;a<25;a++)for(let b=1;b<25;b++)if(mul(a,b)===1)iv[a]=b;
const A=(b,s)=>{if(!b)throw Error(s)};
const p=5,n=125, idx=(i,j,k)=>((i%p)*p+j%p)*p+k%p, zero=(k=n)=>new Uint8Array(k), e=(j,k=n)=>{let r=zero(k);r[j]=1;return r};
function span(k){let B=Array(k),r=0;
 return {add(v){let x=v.slice();for(let i=0;i<k;i++)if(x[i]){
  if(B[i]){const f=neg(x[i]);for(let j=i;j<k;j++)x[j]=add(x[j],mul(f,B[i][j]));}
  else {const f=iv[x[i]];for(let j=i;j<k;j++)x[j]=mul(f,x[j]);B[i]=x;r++;return true;}
 }return false;},rank(){return r}};
}
function step(v,b){const c=neg(add(1,b)),w=zero();for(let i=0;i<p;i++)for(let j=0;j<p;j++)for(let k=0;k<p;k++){
 const a=v[idx(i,j,k)];if(!a)continue;
 const X=idx(i+1,j,k),Y=idx(i,j+1,k+i),O=idx(i,j,k);
 w[X]=add(w[X],a);w[Y]=add(w[Y],mul(b,a));w[O]=add(w[O],mul(c,a));
}return w;}
function layerRank(rows,b,T){let B=span(n),r=rows.map(i=>e(i)),counts=[];for(let k=0;k<T;k++){for(const v of r)B.add(v);counts.push(B.rank());r=r.map(v=>step(v,b));}return counts;}
const z=Array.from({length:5},()=>zero(4));z[0][0]=1;
for(let i=1;i<5;i++)for(let j=0;j<4;j++)z[i][j]=add(z[i-1][j],j?z[i-1][j-1]:0);
function pmul(u,v){const t=zero(4);for(let i=0;i<4;i++)for(let j=0;i+j<4;j++)t[i+j]=add(t[i+j],mul(u[i],v[j]));return t}
const b=5, U=span(4), phases=[];let f=z[0];
for(let i=0;i<4;i++){
 for(let a=0;a<5;a++)if(U.add(pmul(z[a],f))){phases.push(a);break}
 f=pmul(f,z[i].map((x,j)=>j?neg(mul(b,x)):1));
}
const sites=[];const Q=span(n);
for(let i=0;i<n;i++)Q.add(step(e(i),b));
for(let i=0;i<4;i++)for(let j=0;j<5;j++){
 let s=idx(i,j,phases[i]);sites.push(s);A(Q.add(e(s)),"base site independent modulo Au");
}
for(let s=0;s<n;s++)if(Q.add(e(s))){sites.push(s);break}
A(sites.length===21,"one extra phase site");
const good=[];
for(let beta of [5,4]){
 let V=Array.from({length:n},(_,i)=>e(i)),ranks=[];
 for(let j=1;j<=10;j++){
  V=V.map(x=>step(x,beta));const D=span(n);for(const x of V)D.add(x);
  const G=beta===5?4*Math.max(10-j,0)+17*Math.max(5-j,0):
     5*Math.max(9-j,0)+15*Math.max(5-j,0)+5*Math.max(1-j,0);
  A(G===D.rank(),"exact power rank");ranks.push(G);
 }good.push(ranks);
}
const rev1=layerRank(sites,b,6), rev2=layerRank(Array.from({length:25},(_,i)=>i),4,5);
A(rev1.at(-1)===125&&rev2.at(-1)===125,"coordinate horizon");
console.log({phases,extra:sites.at(-1),extension:rev1,opposite:rev2,ranks:good});
```
