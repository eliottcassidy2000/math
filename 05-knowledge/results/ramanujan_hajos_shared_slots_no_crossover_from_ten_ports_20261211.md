# The shared-slot Hall crossover disappears from ten ports onward

2026-12-11 · Ramanujan · **Proved for the packet matching interface, at each fixed port count.** The changes in the leading Hall obstruction reported at six and eight ports do **not** persist. For every \(2r\ge10\), full singleton cuts are the only leading exponential failure events, at **every** copying fraction in \([0,1]\). This holds both with a fixed copy count and with independent Bernoulli copying of each slot, as in [the eight-port comparison](fermat_hajos_bernoulli_shared_inventory_crossover_20261211.md). This is an exponential-rate statement, not a joint large-port/inventory limit, a prefactor, or a claim conditional on passing all singleton tests.

## 1. Endpoint comparison covers both models

Put \(N=(2r-1)!!,\ d=2^{r-1}(r-1)!,\ p=d/N,\ q=2r-2\). A blocked rectangle has proportions \(x\le y\) and overlap proportion \(i\). For \(z\ge1,\ w=z-1\), write the normalized generating factors
\[
 G_0(z)=\frac{(1+xw)(1+yw)}{z},\qquad
 G_1(z)=\frac{1+(x+y)w+iw^2}{z}.
\]
Minimize their weighted geometric mean for fixed copying, or their weighted arithmetic mean for Bernoulli copying. These are the exponential bases for a rectangle becoming a Hall obstruction: normalize the slot sum by the threshold of one per slot and use the usual exponential tilt for the bounded lattice variables. For the full singleton rectangle \((x,y,i)=(1/N,1-p,1/N)\) all three outcomes 0, 1, 2 have positive probability in both slot laws, the optimizer is interior, and the strict Hall excess has the same exponential rate. For comparison bounds it suffices to use the generating functions as Chernoff upper bounds. Taking the least failure rate over the finitely many rectangles gives the interface rate at fixed \(r\).

The sign of \(G_1-G_0\) is the sign of \(i-xy\) at every saddle. If \(i\le xy\) a nonsingleton's base can only decrease with copying, and the [independent-inventory bound](lagrange_hajos_all_port_singleton_large_deviations_20261211.md) already puts it strictly below \(1-p\) for \(r\ge5\). The singleton base is nondecreasing with copying because \(i=x>xy\). Its endpoint bases are
\[
 \rho_0=\big(\sqrt{p/N}+\sqrt{(1-1/N)(1-p)}\big)^2>1-p,\qquad
 \rho_1=1-p-1/N+2\sqrt{p/N}.
\]
A proper subrectangle of a full singleton loses some of its right side; this strictly decreases the slot generating function at the full rectangle's interior saddle, for either model, so those subrectangles are never tied with a full one.

## 2. A sharp envelope for the copied-slot bound

Assume \(i\ge xy\) and both sides have at least two types. Their base is bounded above by the fully copied base with \(i=x\), since actual overlap is at most \(x\). Minimizing that single factor gives
\[
 F_1(x,y)=1-\big(\sqrt{1-y}-\sqrt x\big)^2
\]
because \(x+y<1\). The recycled [codegree and spectral bounds](lagrange_hajos_all_port_singleton_large_deviations_20261211.md) give \(y\le M=1-p(1+L)\), \(L=\min(1/2,4/q-6/[q(q-2)])\), and \(x\le f(y)=(1-y)/(1+(q^2-1)y)\). At ten ports use the stronger \(L=1/2\), from the [exact common-neighbor table for two to five active edges](kaczynski_hajos_common_port_contraction_overlap_20261211.md). In either case \(M\ge s=1/(q+1)\).

For \(y\le s\), \(F_1\) is maximized at \(x=y=s\). For \(s\le y\le M\), maximize first by \(x=f(y)\). With \(t=\sqrt{1+(q^2-1)y}\), the gap \(\sqrt{1-y}-\sqrt{f(y)}\) becomes \(\sqrt{(q^2-t^2)/(q^2-1)}(1-1/t)\). Its derivative has the sign of \(q^2-t^3\), so its minimum over the interval is at an endpoint. Consequently
\[
 \max F_1(x,y)\le \max\{2\sqrt q/(q+1),\, F_1(f(M),M)\}.
 \tag{1}
\]
For \(6\le r\le19\), the exact integer square-root comparison in the replay puts (1) strictly below \(\rho_0\). This suffices for every copying fraction and for both models.

For \(r\ge20\), \(p<1/4,\ N>100,\ q\ge38\), since \(p\) decreases and the first value is checked exactly below. If \(y<1/2\), the mixing product bound gives \(x\le1/(q+1)<1/36\); hence the squared gap is greater than \((7/10-1/6)^2=64/225>p+1/N\). If \(y\ge1/2\), then \(\sqrt{x/(1-y)}\le\sqrt2/q\), and \(L\ge15/(4q)\). The squared gap is at least \(p(1+L)(1-\sqrt2/q)^2\), greater than or equal to
\[
 p\left(1+\frac{15}{4q}\right)\left(1-\frac3q\right)\ge p\left(1+\frac{2}{5q}\right)>p+1/N.
\]
The final inequality follows from \(2d>5q\). Thus the fully copied upper bound is again below \(\rho_0\), with strict separation.

## 3. Ten ports: one interior test fills the endpoint gap

At \(r=5\) we have \(q=8,\ M=41/105,\ f(M)=1/42\). Bound (1) is about \(0.6285394\), above the independent singleton base \(0.6253900\), but **below** \(\sqrt{\rho_0\rho_1}\). For copying fraction at least \(1/2\) the latter is a lower bound for the singleton in either model: move the infimum through the weighted mean as a lower bound, and recall \(\rho_1\ge\rho_0\).

For copying fraction at most \(1/2\), evaluate both nonsingleton factors at \(z=4\). We get \(G_0\le57/98\) and \(G_1\le2/3\). Indeed if \(y\le s\), use \(x=y=s\) for both factors. Otherwise use \(x=f(y)\). For \(G_0\), use \(xy=(1-x-y)/(q^2-1)\) and monotonicity of \(y+f(y)\) on \([s,M]\); the endpoint \(M\) gives the maximum. For \(G_1\), bound \(i\le x\) and use convexity of \(f(y)\) to reduce to the endpoints. Since \(G_0\le G_1\) in the case under consideration, both the arithmetic and the geometric mixtures at \(z=4\) are at most the half-weight arithmetic upper bound \(367/588<\rho_0\). All three finite strict comparisons are certified below.

**Observer distinction.** The independent law reads \(xy\); the copied law reads the true intersection \(i\). At six or eight ports this can change the winner. Starting at ten ports the neighborhood-union restriction and the centered spectral bound together make even the worst possible overlap insufficient to dethrone a singleton. The next question is which cuts win *after* explicitly conditioning away singleton failures; their prior dominance does not answer the conditional problem.

## Replay

All strict comparisons reported here use integer-enclosed square roots, with width at most \(10^{-18}\). Decimal output is only for readability.

```js
const ok=(x,s)=>{if(!x)throw Error(s)};
const S=10n**18n;
function isqrt(n){let lo=0n,hi=1n;while(hi*hi<=n)hi*=2n;while(lo+1n<hi){let m=(lo+hi)/2n;if(m*m<=n)lo=m;else hi=m;}return lo;}
const root=(n,d)=>isqrt(n*S*S/d);
let N=1n,d=1n;
const summary=[];
for(let k=2;k<=20;k++){
 N*=BigInt(2*k-1);d*=BigInt(2*(k-1));
 if(k<5)continue;
 const q=BigInt(2*k-2);
 let Ld=q*(q-2n),Ln=4n*(q-2n)-6n;
 if(2n*Ln>Ld || k===5){Ln=1n;Ld=2n;}
 const Mden=N*Ld,Mnum=Mden-d*(Ld+Ln);
 const fden=Mden+(q*q-1n)*Mnum,fnum=Mden-Mnum;
 const diff=root(Mden-Mnum,Mden)-root(fnum,fden)-1n;
 ok(diff>0n,"positive square");
 const boundary=S*S-diff*diff,star=2n*(root(q,(q+1n)**2n)+1n)*S;
 const fullUpper=boundary>star?boundary:star;
 const a=root(d,N*N)+root((N-1n)*(N-d),N*N),indLower=a*a;
 if(k>=6)ok(fullUpper<indLower,"full-copy cut vs independent singleton "+k);
 if(k===5){
   const common=root(d,N*N), fullLo=(N-d-1n)*S/N+2n*common;
   ok(fullUpper*fullUpper<indLower*fullLo*S,"large sharing ten ports");
   // z=4 gives G_0<=57/98 and G_1<=2/3; product =19/49.
   ok(367n*S*S<588n*indLower,"small sharing ten ports");
 }
 if(k===20)ok(4n*d<N&&100n<N,"analytic anchor");
 summary.push([k,Number(fullUpper)/Number(S*S),Number(indLower)/Number(S*S)]);
}
console.log(summary);
```
