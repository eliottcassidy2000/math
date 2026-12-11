# Erdős #25: Prime cores give exact Haar support and a finite-cover exponent

**PROVED for finite rotation selectors.** Fix irrational \(0<\alpha<1\) and mark modulus \(m\) by \(a_m=\lfloor\alpha m\rfloor\). A selector may inspect \(m\bmod Q\), \(a_m\bmod Q\), and finitely many real rotations of \(m\), including rotations dependent on \(\alpha\). The conclusion is an exact congruence support, with full natural and logarithmic density *inside* that support. The unactivated profinite union has the same measure, and already the moduli of the form \(d p\), \(d\mid Q,\ p\) prime, exhaust that measure. For this prime-core subfamily, the escape probability past a modulus cutoff \(X\) has an explicit power of \(\log X\). This complements the [reciprocal-clock density argument](erdos25_irrational_slope_beatty_reciprocal_covariance_erdos_20261211.md) and does not settle unrestricted [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25).

## Selector and supported classes

Assume \(1,\alpha,\gamma_1,\ldots,\gamma_s\) are rationally independent. For each \(r,b\bmod Q\), take a Jordan-measurable gate \(V_{r,b}\subset(0,1)\times\mathbb T^s\), either empty or of positive volume \(v_{r,b}\). Include \(m\) if for \(r=m\bmod Q\), \(b=a_m\bmod Q\),
\[
    \bigl(\{\alpha m\},\ \boldsymbol\gamma m/Q\bmod1\bigr)\in V_{r,b}.
\]
Every selected row contributes only to classes \(u\bmod Q\) with
\[
    \gcd(r,Q)\mid (u-b).
\]
Indeed \(\gcd(m,Q)=\gcd(r,Q)\). These conditions give a necessary support by congruences, for activated integers and for unactivated profinite points alike. Put
\[
 S=\bigcup_{v_{r,b}>0}\{u\bmod Q:\gcd(r,Q)\mid (u-b)\}.
\]
Below we prove sufficiency up to a null set in every such class. In particular the actual density and Haar measure both equal \(|S|/Q\). The activation threshold can be arbitrary and finite for each row: no uniform bound in terms of the modulus is required in this result.

## Prime-core product and coefficient

Retain only selected rows \(m=d p\) with \(d\mid Q\) and \(p>P_0(\alpha,Q)\) prime. Here \(P_0\) is any sufficiently large fixed cutoff, so \(p\nmid Q\), \(p>\tau(Q)\) and the distinct-core residue claim below holds. Let \(E_u(X)\) be the relative Haar measure of the part of the cylinder \(u\bmod Q\) not covered by these unactivated rows with \(m\le X\). Then
\[
 \log E_u(X)=-(\kappa_u+o(1))\log\log X,\qquad
 \boxed{\displaystyle
 \kappa_u=\frac1Q\sum_{\substack{r,b\bmod Q\\g=\gcd(r,Q),\ g\mid u-b}}
      \frac{v_{r,b}}{\varphi(Q/g)}.}
\]
In particular \(E_u(X)\to0\) exactly when \(u\in S\); outside \(S\), \(E_u(X)=1\). The exponent is for this explicit subfamily, not a lower bound on the uncovered portion when every selected modulus is used.

To prove the formula fix an output cylinder \(u\bmod Q\). The gate at \(m=dp\) is compatible with this cylinder exactly when \(d\mid u-a_{dp}\); if compatible it specifies the single residue \(a_{dp}\bmod p\). For \(d\ne e\) dividing \(Q\), the residues \(a_{dp},a_{ep}\bmod p\) are different for all sufficiently large \(p\), since
\[
   \frac{a_{dp}-a_{ep}}{p}=\alpha(d-e)+O(1/p)
\]
and the limit is not an integer. Thus every compatible selected core at a given large prime consumes one distinct class. Across different primes the restrictions are independent by CRT, even after conditioning on \(u\bmod Q\). With \(k_p=k_p(u,X)\) eligible core rows at \(p\),
\[
 E_u(X)=\prod_{p>P_0}\bigl(1-k_p/p\bigr),\qquad
 \log E_u(X)=-\sum_{p>P_0}k_p/p+O_Q(1).
\]
The same logarithmic exponent holds after further conditioning on any fixed compatible residue class modulo another modulus: discard its finitely many prime divisors for the calculation. For an exact product with that extra condition, those finite primes may contribute a different factor, possibly zero; the exponent assertion refers to the subfamily with those primes omitted.

For \(p\equiv c\bmod Q\) a unit and \(d\mid Q\), \(m\bmod Q=dc\bmod Q\), and \(d=\gcd(dc,Q)\). The prime mark
\[
 \bigl(\alpha p/Q,\boldsymbol\gamma p/Q\bigr)\bmod1
\]
is Haar-equidistributed on its torus separately in every such prime progression. This is the classical [Vinogradov prime equidistribution theorem](https://api.repository.cam.ac.uk/server/api/core/bitstreams/e1beec13-25bd-4130-81af-3c339a4d2508/content#page=1): in the character test, restricting to a progression shifts an irrational frequency by finitely many rational ones, still irrational, and the prime number theorem in the fixed progression normalizes the mean. Multiplying the mark by \(d\) preserves Haar measure. The first coordinate, cut into \(Q\) equal intervals, reads \(b=\lfloor\alpha d p\rfloor\bmod Q\) and the remaining fractional part. Consequently the mean occurrence of gate \(r=dc,b\) in this progression is \(v_{r,b}/Q\). Partial summation yields reciprocal-prime weight \((v_{r,b}/(Q\varphi(Q))+o(1))\log\log X\), even with the cutoff \(p\le X/d\). For a given \(r\) with \(g=\gcd(r,Q)\), precisely \(\varphi(Q)/\varphi(Q/g)\) unit classes \(c\bmod Q\) have \(gc\equiv r\bmod Q\), by surjectivity of unit-group reduction. The displayed coefficient follows.

On \(u\in S\), positivity of \(\kappa_u\) means this explicit subfamily has full relative Haar measure. Each finite bank realizes its Haar measure as relative natural density by periodicity. Turning on its finitely many activation thresholds does not affect that density. Increasing the finite banks gives lower relative natural density one for the full activated union. Necessity already gave no hits outside \(S\). This proves the Haar agreement without transferring a conditional real-clock calculation to \(\widehat{\mathbb Z}\).

**Two consequences.** If only \(m\equiv0\bmod Q\) are allowed, \(\kappa_u=v_{0,u}/Q\). This realizes any prescribed vector in \([0,1/Q]^Q\) with these gates, and in particular any congruence support. Also, deleting rows of the prime-core form with total reciprocal-prime weight \(o(\log\log X)\) up to \(m\le X\) leaves all exponents unchanged: its change in \(-\log E_u(X)\) is at most \(O_Q(1)\) plus that deleted reciprocal weight. Arbitrary zero-density deletions of moduli are not covered; they could delete every prime-core row.

## Normalizing dependent rotations

The selector form also covers any fixed modulus filter combined with finitely many arbitrary real rotations \(\{\beta_i m\}\) tested against finite unions of boxes with rational endpoints (and Boolean operations on such tests). Pick a rational basis \(1,\alpha,\gamma_1,\ldots,\gamma_s\) for the span of the frequencies together with \(1,\alpha\), and enlarge \(Q\) to clear coefficient denominators and to be a multiple of the original congruence modulus. The rational part of each \(\beta_i m\) is fixed modulo 1 by \(r=m\bmod Q\). Its other parts are integer linear combinations of \(\alpha m/Q,\boldsymbol\gamma m/Q\). Fixing \(b\) expresses the first coordinate as \((b+\{\alpha m\})/Q\). The resulting gate is a finite Boolean combination of rational slab conditions on a compact cell. Constant conditions can be evaluated directly. A boundary of any original irrational rotation cannot be attained by an integer \(m\), since the endpoint is rational. Hence a gate of zero volume in this normal form yields no admissible \(m\) and can be discarded; the floor boundary \(\{\alpha m\}=0\) is likewise never attained. Positive-volume gates are Jordan measurable. This reduction uses rational linear independence, not independence over \(\mathbb Q(\alpha)\).

## Exact replay

For \(Q\le25\) and a rational bracket for \(\alpha=\sqrt2-1\), check the residue gating, the coefficient compression over the unit groups, eventual separation of distinct cores, and actual CRT counts in finite banks of up to three primes. The asymptotic is analytic, not a fit to these finite banks.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
const B=10n**18n;
let lo=0n,hi=B;
while(hi-lo>1n){const t=(lo+hi)/2n;if((B+t)**2n<2n*B*B)lo=t;else hi=t;}
const ids=n=>Array.from({length:n},(_,i)=>i);
const primes=ids(501).filter(n=>n>=2&&!ids(Math.floor(Math.sqrt(n))+1).some(d=>d>=2&&n%d===0));
const weight=(Q,r,b)=>(Q+13*r+7*b+r*b)%6;
function mark(Q,d,p){
 const m=d*p,L=BigInt(m)*lo,H=BigInt(m)*hi,a=Number(L/B),b=a%Q;
 if(L/B!==H/B)throw Error("algebraic interval");
 const z=BigInt(weight(Q,m%Q,b))*B,u=5n*(L%B),v=5n*(H%B);
 if((u<z)!==(v<z))throw Error("box boundary");
 return [a,b,u<z];
}
let rates=0,collisionChecks=0,crtPoints=0,crtFibers=0;
for(let Q=1;Q<=25;Q++){
 const U=ids(Q).filter(c=>gcd(c,Q)===1),D=ids(Q+1).filter(d=>d&&Q%d===0);
 const N=new Map(D.map(d=>[d,ids(Q/d).filter(c=>gcd(c,Q/d)===1).length]));
 let delt=B;
 for(let h=1;h<=Q;h++){
  const l=BigInt(h)*lo,u=BigInt(h)*hi;
  if(l/B!==u/B)throw Error("spacing bracket");
  const e=l%B < B-u%B ? l%B : B-u%B;if(e<delt)delt=e;
 }
 for(const p of primes.filter(p=>Q%p&&BigInt(p)*delt>B)){
  const V=new Set(D.map(d=>mark(Q,d,p)[0]%p));
  if(V.size!==D.length)throw Error("collision");
  collisionChecks++;
 }
 for(let u=0;u<Q;u++){
  let a=0,b=0;
  for(const c of U)for(const d of D)for(const v of ids(Q))if((u-v)%d===0)a+=weight(Q,d*c%Q,v);
  for(let r=0;r<Q;r++){
   const d=gcd(r,Q);
   for(const v of ids(Q))if((u-v)%d===0)b+=weight(Q,r,v)*U.length/N.get(d);
  }
  if(a!==b)throw Error("compress exponent");
  rates++;
  const P=[11,13,17].filter(p=>Q%p),period=P.reduce((a,p)=>a*p,1);
  const K=P.map(p=>{const S=new Set();for(const d of D){const [a,b,yes]=mark(Q,d,p);if(yes&&(u-b)%d===0)S.add(a%p);}return S;});
  let count=0;
  for(let k=0;k<period;k++){
   const x=u+Q*k;
   if(P.every((p,j)=>!K[j].has(x%p)))count++;
   crtPoints++;
  }
  if(count!==P.reduce((a,p,j)=>a*(p-K[j].size),1))throw Error("Euler product");
  crtFibers++;
 }
}
console.log({rates,collisionChecks,crtPoints,crtFibers});
```

Output: `rates=325, collisionChecks=2169, crtPoints=649077, crtFibers=325`.
