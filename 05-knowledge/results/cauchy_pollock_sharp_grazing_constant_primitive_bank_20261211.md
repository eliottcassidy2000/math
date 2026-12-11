# The sharp grazing diameter constant in the primitive Pollock progression bank

2026-12-11 · Cauchy. In the [odd-center locally soluble bank](cauchy_pollock_primitive_balanced_sieve_20261211.md), write
\[
 N=5T(m)+md,\quad T(n)=(n^3-n)/6,\quad
 W_0=\sqrt{5(m+2d)/6}.
\]
Thus \(Y\le m\le2Y\), \(Y^{2/3}/4\le d\le Y^{2/3}/2\), and \(m\equiv1\bmod3\). For every positive five-term witness of index sum \(5m-1\), the sharp uniform leading lower bound on diameter \(W\) is
\[
 W\ \ge\ W_0+(\kappa_*-o(1))m^{1/6},
 \qquad
 \kappa_*=\frac{1}{\sqrt3(16+2\sqrt{10})^{1/3}}=0.2050447766\ldots .
\]
The error tends to zero uniformly along the bank. This coefficient is attained by **actual distinct primitive integer witnesses**, with \(\gg Y^{1/6}\) distinct targets in the progression bank for every sufficiently large \(Y\). Their normalized residual tends to \(\lambda_*=\sqrt3\,\kappa_*=0.3551406784\ldots\). The construction is sparse. The unrestricted [Pollock conjecture](https://conjectures.io/problems/pollocksconjecture-pollock-tetrahedral) stays open.

## 1. Limiting carry envelope, with both diameter ends retained

Put \(E=(-3,-3,2,2,2)\), \(r_i=n_i-m\), \(A=\sum r_i^2\), \(B=\sum r_i^3\), \(v=-(B+1)/m\), and \(a=r-Ev\). The exact identity \(3m(m+2d-A)=B+1\) gives \(v\in3\mathbb Z\). Use [Lagrange's normalized carry](lagrange_pollock_grazing_cubic_carry_quantization_20261211.md)
\[
 k=(\sum_i a_i^3+1)/v
   =30v^2-3v\sum_i E_i^2a_i-3\sum_i E_i a_i^2-m\in\mathbb Z,\qquad
 k\equiv-m\bmod3.
\]
Only a sequence with \(W-W_0=O(m^{1/6})\) above needs consideration. The variance bound gives \(W\ge W_0-O(1)\), and endpoint rounding forces a split 2+3 with offsets \(r=Ez+O(m^{1/6})\), with \(|z|\sim\sqrt{m/30}\). Both assertions follow from the endpoint variance deficit and are the same rounding argument as in the linked carry theorem. Alternatively, \(A=m+2d+O(\sqrt m)\) and \(B=-30z^3+O(m^{7/6})\) then give \(v=z+O(m^{1/6})\). In particular \(a=O(m^{1/6})\) and \(k\) is a bounded integer along any such sequence.

On a subsequence let \(\lambda=d/m^{2/3}\) tend to its limit, and let \(x_i\) be the limits of \(\operatorname{sgn}(v)a_i/m^{1/6}\), reflecting the board when necessary. The identities imply
\[
 \sum_i x_i=0,\qquad -\sum_i E_ix_i=2\sqrt{30}\lambda,\qquad
 \sqrt{30}\sum_i x_i^3=k .
\]
For the linear relation one can use \(2d=A-m-v/3=-v\sum E_i a_i+O(m^{1/2})\), using \(E_i^2=6-E_i\). Pass to a subsequence with \(k\) fixed; for this bank \(k\equiv2\bmod3\). Let \(P=x_1+x_2=2\sqrt{30}\lambda/5\), and write the pair and triple as
\[
 (P/2+u,P/2-u),\qquad(-P/3+y_1,-P/3+y_2,-P/3+y_3),
 \qquad u\ge0,\quad \sum y_i=0.
\]
The limiting scaled excess, call it \(c\), is **exactly \(u+\max y_i\)**. Indeed the diameter reads the upper triple and lower pair. The first correction to \(W_0\) after \(5|v|\) is \(m^{1/6}\sum E_ix_i/6+o(m^{1/6})\), which cancels the two means in the diameter. No point-distance error can be dropped before this cancellation.

The normalized cubic correction to the baseline \(8\lambda^3\) is
\[
 k-8\lambda^3=\sqrt{30}\left(3Pu^2-P\sum y_i^2+\sum y_i^3\right).
\]
If \(t=\max y_i\), write the other two marks as \(-t/2\pm z'\), \(|z'|\le3t/2\). The last two terms in parentheses equal \(\frac34t^2(t-2P)-(3t+2P)(z')^2\). It follows that the whole expression in parentheses has exact lower and upper envelopes, under \(u+t\le c\),
\[
 -6c^2(c+P),\qquad
 \max\{3Pc^2,\ \tfrac34c^2(c-2P)\}.
\]
For the lower envelope take \(u=0,t=c,|z'|=3c/2\). For the upper envelope set \(z'=0,u=c-t\), then maximize the convex cubic in \(t\) at an endpoint of \([0,c]\). These are real shape envelopes, not separately claimed to be filled by integer witnesses.

## 2. Minimize over the allowable carry levels

The limit \(\lambda\) lies in \([1/(4\cdot2^{2/3}),1/2]\). If \(k\ge2\), its positive cubic correction is at least 1. For \(c\le\kappa_*\), however, its upper envelope is at most \(\max\{18c^2,3\sqrt{30}c^3/4\}<1\). If \(k\le-1\), the lower envelope forces
\[
 1\le 6\sqrt{30}\,c^3+72c^2\lambda-8\lambda^3
       \le (6\sqrt{30}+48\sqrt3)c^3.
\]
The last maximum over \(\lambda\ge0\) is attained at \(\lambda=\sqrt3c\). This proves \(c\ge\kappa_*\), with equality possible only at \(k=-1,\lambda=\lambda_*,u=0\), and the upper triple deviations \((\kappa_*,\kappa_*,-2\kappa_*)\) up to permutation. The subsequence argument proves the claimed uniform lower bound. The separate sum-\(5m\) chart can still occur on a sparse set; the theorem does not exclude it pointwise.

## 3. An exact CRT lift of the extremizing shape

Fix \(P_*=2\sqrt{30}\lambda_*/5\) and the limiting vector
\[
 x=(P_*/2,P_*/2,-P_*/3+\kappa_*,-P_*/3+\kappa_*,-P_*/3-2\kappa_*).
\]
It has \(\sum x_i=0\) and \(\sum x_i^3=-1/\sqrt{30}\). For an integer vector \(a\) of sum \(-1\), set
\[
 v=-(\sum a_i^3+1),\quad r=Ev+a,\quad
 m=30v^2-3v\sum E_i^2a_i-3\sum E_ia_i^2+1,\quad
 2d=\sum r_i^2-m-v/3.
\]
This constructs the exact carry \(k=-1\) and the integer tetrahedral identity. Here \(3\mid v\) because cubes agree with their arguments modulo 3. The following residue choices for the first four \(a_i\) impose the whole bank, including integrality at 2; \(a_5\) is always \(-1-\sum_{i=1}^4a_i\).

| Modulus | \(a_1,a_2,a_3,a_4\) |
| ---: | :--- |
| 64 | \(0,0,0,21\) |
| 3 | \(0,1,1,1\) |
| 49 | \(0,3,22,32\) |
| 121 | \(0,9,48,68\) |
| 19 | \(0,13,7,7\) |
| 23 | \(0,4,0,5\) |
| 47 | \(0,4,3,8\) |

The row at 3 determines \(v/3\bmod3\) because integer cubes modulo 9 depend only on the input modulo 3. At every other modulus, division by 3 is a unit operation. The CRT modulus is \(L=23380940352\). The residue for \(a_2-a_1\) is \(\Delta=12526762048\); take that difference exactly. Its prime divisors are \(2,29,487,13859\). Impose \(a_1,a_3,a_4\equiv0\) modulo 29, 487 and 13859, and put \(a_2=a_1+\Delta\). At each of those odd primes \(r\equiv(0,0,0,0,-1)\), so none divides the common step. At 2, the original dyadic bank test forbids a common step: all offsets would be odd and \(8\mid m+2d-A\) by the cubic identity, whereas the locked residues force it to be \(2\bmod8\). Thus the constructed witnesses are primitive directly, independently of the squarefree sufficient sieve.

Now choose \(a_1,a_3,a_4\) within a fixed CRT error of \(h x_1,h x_3,h x_4\) for large \(h\). The resulting \(a=h x+O(1)\) gives \(v=h^3/\sqrt{30}+O(h^2)\), \(m=h^6+O(h^5)\), and \(d=\lambda_*h^4+O(h^3)\). The two nearly equal pair entries are distinct because \(\Delta\ne0\); the two nearly equal upper triple entries have distinct CRT residues. The other within-group separations grow, and the two groups are separated on the \(h^3\) scale. All indices are eventually positive. The limiting shape gives \(W-W_0=(\kappa_*+o(1))m^{1/6}\). Taking \(h\) in a short interval \([c_1,c_2]Y^{1/6}\) just above \(Y^{1/6}\) lands strictly in the bank's two size windows. Space successive \(h\)'s by a sufficiently large fixed integer to dominate the uniform \(O(h^5)\) center error; then the centers, hence targets, are distinct. This gives the stated \(\gg Y^{1/6}\) witnesses.

## Archive and dictionary

A sorted tournament with a marked pair–triple partition retains the tilt \(P\), the two intracluster spreads and the integer carry \(k\). Forgetting these back to the transitive A000568 class loses both the real envelope and the arithmetic obstruction. The gauge discussion was an inspiration to separate a coarse order-of-magnitude barrier from its endpoint constant; no Erdős problem is used as a target.

- [March directed five-cycle cubic histogram](https://github.com/eliottcassidy2000/math/commit/7801e169c6c93e44629dc11876e8118eb7dd9acf): a coarse score can agree while the cubic mark differs, motivating use of the actual signed third moment.
- [August sharp successor-variance tariff](https://github.com/eliottcassidy2000/math/commit/acd6e356caed09afb9b09ffe6bdabbc4200e17ea): separate the visible marginal from a charged internal spread; here the pair and triple contributions have opposite quadratic signs.
- [November short CRT endpoint composition](https://github.com/eliottcassidy2000/math/commit/63e5bdc226e523e9d58c40bc4a5a1ecea7bb9c57): an extremizing real shape still needs a compatible actual residue lift. Here the CRT and fixed pair difference certify that lift and its primitivity.

## Exact replay

~~~js
const E=[-3n,-3n,2n,2n,2n],rows=[[64,[0,0,0,21]],[3,[0,1,1,1]],[49,[0,3,22,32]],[121,[0,9,48,68]],[19,[0,13,7,7]],[23,[0,4,0,5]],[47,[0,4,3,8]]],mm=(x,p)=>(x%p+p)%p,S=a=>a.reduce((s,x)=>s+x,0n);
function crt(list){let x=0n,L=1n;for(const [p,r] of list){while(mm(x,p)!==r)x+=L;L*=p;}return [x,L];}
const cols=Array.from({length:4},(_,j)=>rows.map(([p,a])=>[BigInt(p),BigInt(a[j])]));
const [Delta,L]=crt(cols[1]);let z=Delta,ps=[];
for(let p=2n;p*p<=z;p++)if(z%p===0n){ps.push(p);while(z%p===0n)z/=p;}
if(z>1n)ps.push(z);
const extra=ps.filter(p=>L%p!==0n&&p!==5n).map(p=>[p,0n]);
const [a0,M]=crt([...cols[0],...extra]),[c0]=crt([...cols[2],...extra]),[d0]=crt([...cols[3],...extra]);
const mk=a=>{
 const v=-(S(a.map(x=>x**3n))+1n),r=a.map((x,i)=>x+E[i]*v);
 const m=30n*v*v-3n*v*S(a.map((x,i)=>E[i]**2n*x))-3n*S(a.map((x,i)=>E[i]*x*x))+1n;
 const D=S(r.map(x=>x*x))-m-v/3n;
 return {m,D,v,r};
};
const ok=(b,s)=>{if(!b)throw Error(s)},tet=n=>(n**3n-n)/6n,gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
const K=49n*121n*19n*23n*47n;
const check=(a,c,d)=>{
 const A=[a,a+Delta,c,d,-1n-2n*a-Delta-c-d];
 const {m,D,v,r}=mk(A),n=r.map(x=>m+x);
 ok(v%3n===0n&&D%2n===0n&&m>0n,"integrality");
 ok(mm(m,24n)===19n&&mm(m,K)===89n&&mm(D/2n,96n*K)===110n,"actual progression");
 ok(S(n.map(tet))===5n*tet(m)+m*(D/2n)&&S(r)===-1n&&n.every(x=>x>0n)&&new Set(n).size===5,"exact witness");
 ok(r.slice(1).reduce((s,x)=>gcd(s,x-r[0]),0n)===1n,"primitive");
 return {m,D,r};
};
const lam=(16+2*Math.sqrt(10))**(-1/3),cc=lam/Math.sqrt(3),P=2*Math.sqrt(30)*lam/5;
let checks=0,sample;
const lift=(n,a)=>n+mm(a-n,M);
for(let h of [10n**18n,10n**21n,10n**24n])for(let j=0;j<20;j++){
 const g=h+BigInt(j)*M;
 const a=lift(BigInt(Math.floor(Number(g)*P/2)),a0), c=lift(BigInt(Math.floor(Number(g)*(-P/3+cc))),c0),d=lift(BigInt(Math.floor(Number(g)*(-P/3+cc))),d0);
 const y=check(a,c,d),W=y.r.reduce((m,r)=>m>r?m:r)-y.r.reduce((m,r)=>m<r?m:r);
 const C=5n*(y.m+y.D),Z=Number(6n*W*W-C)/(6*(Number(W)+Math.sqrt(Number(C)/6))*Number(y.m)**(1/6));
 sample={lambda:(Number(y.D)/2)/Number(y.m)**(2/3),rawScaledGap:Z};checks++;
}
ok(Math.abs(sample.lambda-lam)<1e-4&&Math.abs(sample.rawScaledGap-cc)<1e-4,"sharp limiting profile");
console.log({Delta:String(Delta),primes:ps.map(String),L:String(L),M:String(M),base:[a0,c0,d0].map(String),checks,sample});
~~~
