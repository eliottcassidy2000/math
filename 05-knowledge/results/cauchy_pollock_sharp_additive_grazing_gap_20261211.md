# The sharp additive correction to Pollock’s grazing diameter

2026-12-11 · Cauchy. In the [odd-center Pollock progression bank](cauchy_pollock_primitive_balanced_sieve_20261211.md), take the five distinct positive indices whose sum is $5m-1$. Let $W_0=\sqrt{5(m+2d)/6}$ and use the exact [leading coefficient](cauchy_pollock_sharp_grazing_constant_primitive_bank_20261211.md) $\kappa=[\sqrt3(16+2\sqrt{10})^{1/3}]^{-1}$ (its decimal is $0.20504307218\ldots$). Put
\[
 \beta=\frac1{36}-\frac{18\sqrt{30}}5\kappa^3=-0.14220245868\ldots.
\]

**Theorem.** On the sign-$\sigma$ carry sheet, the best additive correction to $W_0+\kappa m^{1/6}$ is $9/2+\sigma\beta+o(1)$, where $\sigma\in\{-1,1\}$ is the sign of $v=-(\sum(n_i-m)^3+1)/m$. The lower bound is uniform over distinct witnesses and the correction is attained by actual primitive witnesses. Thus the globally better sheet is $v>0$, with additive correction $4.3577975413\ldots$ rather than $4.6422024587\ldots$. On either sheet, every fixed window extending a positive constant above its sharp additive correction contains $\Theta(Y^{1/4})$ actual primitive targets in the bank box. Equality requires a two-unit gap in the pair and a seven-unit gap between the two diameter-facing members of the triple. This does not settle any other sum leaf or unrestricted Pollock.

This concerns the fixed-additive regime outside the hypothesis $\epsilon Y^{1/6}\to\infty$ of [Riemann’s volume constant](riemann_pollock_grazing_leading_constant_primitive_sieve_20261211.md). In particular the modular sieve factor for the growing window does not decide which fixed lattice gaps first occur.

## 1. Keep the affine shift through the sign reversal

Reuse the [two-linear, one-quadratic shape coordinates](cauchy_pollock_grazing_window_count_20261211.md). Write $E=(-3,-3,2,2,2)$, $r=n-m$, $a=r-Ev$, $\sum a=-1$, $V=|v|$, $b=\sigma(a+\mathbf1/5)$, and $C=-\sum b_i^3$. Any sequence with bounded additive excess has carry $k=-1$ by the strict leading extremizer. Let $h=(30C^2)^{1/6}$ and $x=b/h$. The sign-normalized pair and triple are as in the linked shape proof, with pair sum $P$, half-gap $u$, triple top deviation $t$, and top gap $g'$; write $c=u+t$, $\lambda=5P/(2\sqrt{30})$ and $\lambda_*=\sqrt3\kappa$. Let $j=2hu$ and $g=hg'$ denote the actual positive integer gaps.

The exact affine change gives $V=C+(3\sigma/5)\sum b_i^2-24\sigma/25$. Since $m=30V^2+O(h^4)$, this gives
\[
 m^{1/6}=h+\frac{\sigma\sqrt{30}}5\sum x_i^2+O(h^{-1}).
\]
Indeed the terms other than $30V^2$ in the exact formula for $m$ are $O(h^4)$, while replacing $V$ by $C$ changes the leading term by order $h^5$. Also $\sum r_i^2=30V^2+2V\sum E_i b_i+\sum b_i^2+1/5$ and $m+2d=\sum r_i^2-\sigma V/3$. Hence
\[
 W_0=5V+\tfrac16\sum E_i b_i-\sigma/36+O(h^{-1}),\qquad
 W-W_0=hc+\sigma/36+O(h^{-1}).
\]
At the extremizer $\sum x_i^2=5P_*^2/6+6\kappa^2=18\kappa^2$, since $P_*=(6\sqrt{10}/5)\kappa$. This explains the *signed* offset $\sigma\beta$, absent in the homogeneous optimization.

For a bounded window the shape deficit gives $u,g'=O(h^{-1})$ and $\lambda-\lambda_*=O(h^{-1/2})$. In the notation of the shape proof, set $A_*=6\sqrt{30}+48\sqrt3$. The exact nonnegative-deficit identity is
\[
 A_*c^3-1=\sqrt{30}G+8(\lambda-\sqrt3c)^2(\lambda+2\sqrt3c)
\]
and the linear part of $G$ at the optimum is $3\kappa(3\kappa+2P_*)(2u+g')$. Divide by $3A_*\kappa^2$, multiply by $h$, use $\sqrt{30}(3\kappa+2P_*)/(A_*\kappa)=1/2$, and obtain
\[
 W-W_0-\kappa m^{1/6}
 = \frac{j+g}{2}+\sigma\beta
   +\frac{8\lambda_*}{A_*\kappa^2}\,h(\lambda-\sqrt3 c)^2+o(1).
\]
The remainder is uniform in any fixed bounded additive window. The last term is nonnegative. If the raw pair sum and triple top deviation track the extremal ray with bounded rounding error, it goes to zero.

## 2. The residue intersection first permits $(j,g)=(2,7)$

For each sign it suffices to examine the 36 positive ordered pairs with $j+g\le9$. Put
\[
 a=(X,X+\sigma j,Z,Z-\sigma g,-1-2X-\sigma j-2Z+\sigma g).
\]
Set $v=-\sum a_i^3-1$, $r=Ev+a$,
\[
 m=30v^2-3v\sum E_i^2a_i-3\sum E_i a_i^2+1,\qquad
 D=\sum r_i^2-m-v/3.
\]
Every actual near-extremal witness has these equations and $D=2d$. Conversely they construct the exact cubic identity. For each row in the following list, run over the full two-dimensional residue grid for $(X,Z)$, testing $D\equiv220$ modulo the row modulus. The test on $m$ is $m\equiv19\bmod8$ in the 64 row, $m\equiv19\bmod3$ in the 3 row, and $m\equiv89$ modulo the row modulus in the other rows. Division by 3 is a unit operation outside 3, and cubes mod 9 depend only on their arguments mod 3, so a common pair $(j,g)$ passes necessarily for any actual witness. The exact intersection on **each** sign is $\{(2,7)\}$. Example compatible rows, independently replayed below:

| Modulus | $(X,Z)$ for $\sigma=1$ | $(X,Z)$ for $\sigma=-1$ |
| ---: | :---: | :---: |
| 64 | $0,20$ | $0,21$ |
| 3 | $1,2$ | $0,1$ |
| 49 | $9,26$ | $11,19$ |
| 121 | $24,87$ | $26,80$ |
| 19 | $11,12$ | $13,5$ |
| 23 | $2,5$ | $4,21$ |
| 47 | $3,20$ | $5,13$ |

This finite certificate excludes small physical gaps, not only the specific four-coordinate coset used for the preceding volume calculation. Combining the rows by CRT gives a free two-dimensional affine lattice of modulus $L=23380940352$; it automatically lifts to $m\equiv19\bmod24$, $m\equiv89\bmod K$, $d\equiv110\bmod96K$ with $K=49\cdot121\cdot19\cdot23\cdot47$. Primitivity is immediate from $\gcd(2,7)=1$. In a fixed short radial interval on the ray, both size windows hold strictly. Choosing $(X,Z)$ by bounded rounding on that ray yields the sharp additive correction on either sign in every sufficiently large box. These are actual integer lifts with positive distinct indices, not a separate local-solubility assumption.

For any fixed extra slack $\delta>0$ beyond a sheet's sharp constant, choose the radial coordinate across a short interval of length $\asymp H=Y^{1/6}$ and the transverse coordinate within $c_\delta H^{1/2}$ of the ray, with $c_\delta>0$ small. The quadratic term is then below $\delta$ and the prior upper counting theorem gives $O(H^{3/2})$. The $\gg_\delta H^{3/2}$ CRT lifts are distinct as targets: the moment decoder still works on the negative sheet. In its notation $p=a_1+a_2$, recover $w=4v-p$ as the nearest integer to $4\sigma\sqrt{m/30}-4/5$; the second moment equation has derivative of magnitude $\asymp H^3$ on the signed candidate interval, so there is at most one integer $v$ there. The two quadratic moments then recover the cluster multisets by the same cubic decoder. No count across both sheets is needed for the per-sheet assertion.

## 3. What the marked object keeps

The unmarked transitive A000568 tournament forgets both physical short-arc lengths and which way the pair–triple split faces. The marked orientation has two distinguished adjacent comparisons, with the same limiting price $1/2$ per unit, and a signed offset that must be computed **after** the affine shift. Ramanujan’s marked conjugate prime-ideal phases and Parmenides’s fixed opposite mask offered two instances where quotienting away a sign keeps the main readout but can change a constrained optimum. Riemann’s ratio-block restriction, Euler’s short two-prime sieve and Hadamard’s finite conflict list suggested intersecting the allowed marked patterns before adding capacity; their prime-density estimates do not transfer to Pollock.

- [May Zeckendorf tournament tiles](https://github.com/eliottcassidy2000/math/commit/3f7707885374c5317349ee27045e3970c3856dee): one short marked tile can have a literal discrete contribution despite a smooth aggregate, prompting the explicit ordered gap cost rather than an undirected diameter-only tax.
- [July cubic critical-value experiment](https://github.com/eliottcassidy2000/math/commit/0868dc07c84c50b1b08bd4e3c1cb60a9ca6a4990): separate a vanishing first derivative from a true flat direction. Here the transverse direction has a positive quadratic penalty; no transcendence claim transfers.
- [October decorated tournament stabilizers](https://github.com/eliottcassidy2000/math/commit/4600b6a22b0db8d61aa202e97f74e8402db0350a): retain named children before quotienting by permutations. Here swapping cluster labels is not a permissible shortcut to discard the $\sigma\beta$ term.

## Exact replay

The local exclusion and integer witnesses are checked with BigInt; the final irrational gap check uses fixed-point roots and is supplementary to the expansion above.

~~~js
const mod=(x,p)=>(x%p+p)%p,E=[-3n,-3n,2n,2n,2n],S=a=>a.reduce((x,y)=>x+y,0n);
function make(x,y,j,g,s){
 const a=[x,x+s*j,y,y-s*g,-1n-2n*x-s*j-2n*y+s*g];
 const v=-S(a.map(z=>z**3n))-1n,r=a.map((z,i)=>z+E[i]*v);
 const m=30n*v*v-3n*v*S(a.map((z,i)=>E[i]**2n*z))-3n*S(a.map((z,i)=>E[i]*z*z))+1n;
 const D=S(r.map(z=>z*z))-m-v/3n;
 return {v,m,D,r};
}
function local(p,j,g,s){
 for(let x=0n;x<p;x++)for(let y=0n;y<p;y++){
  const {m,D}=make(x,y,j,g,s);
  if(mod(D-220n,p) || mod(m-(p===64n||p===3n?19n:89n),p===64n?8n:p))continue;
  return [x,y];
 }
 return null;
}
const M=[64n,3n,49n,121n,19n,23n,47n],L=M.reduce((a,b)=>a*b,1n),K=L/192n,ok=(c,msg)=>{if(!c)throw Error(msg)};
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
function crt(rr){let x=0n,b=1n;for(const [i,p] of M.entries()){while(mod(x,p)!==rr[i])x+=b;b*=p;}return x;}
const k=(16+2*Math.sqrt(10))**(-1/3)/Math.sqrt(3),P=6*Math.sqrt(10)*k/5;
const beta=1/36-18*Math.sqrt(30)*k**3/5;
  const Q=10n**62n;
  function nth(z,e){let a=0n,b=1n;for(;b**e<=z;b*=2n){}while(b-a>1n){let c=(a+b)/2n;if(c**e<=z)a=c;else b=c;}return a;}
  const rt3=nth(3n*Q**2n,2n),rt10=nth(10n*Q**2n,2n);
  const scale=nth((16n*Q+2n*rt10)*Q**2n,3n);
  const coeff=Q**3n/(rt3*scale);

const pq=6n*rt10*coeff/(5n*Q);
let checks=0,cert={};
for(const s of [1n,-1n]){
 let hits=[];
 for(let k=2n;k<=9n;k++)for(let j=1n;j<k;j++){
  const g=k-j,rr=M.map(p=>local(p,j,g,s));
  if(rr.every(Boolean))hits.push({j,g,rr});
 }
 ok(hits.length===1 && hits[0].j===2n && hits[0].g===7n,"local phase optimum");
 const rr=hits[0].rr;
 cert[String(s)]=rr.map(a=>a.map(Number));
 const x0=crt(rr.map(x=>x[0])),y0=crt(rr.map(x=>x[1]));
 for(const H of [10n**28n,10n**32n,10n**36n]) for(let i=0n;i<15n;i++){
  const h=H+i*L,x=s*h*pq/(2n*Q),y=s*h*(3n*coeff-pq)/(3n*Q);
  const {m,D,v,r}=make(x+mod(x0-x,L),y+mod(y0-y,L),2n,7n,s);
  const n=r.map(z=>z+m),W=r.reduce((x,y)=>x>y?x:y)-r.reduce((x,y)=>x<y?x:y),T=z=>(z**3n-z)/6n;
  ok(s*v>0n && D%2n===0n && mod(m-19n,24n)===0n && mod(m-89n,K)===0n && mod(D/2n-110n,96n*K)===0n,"bank");
  ok(n.every(z=>z>0n) && new Set(n).size===5 && S(r)===-1n && S(n.map(T))===5n*T(m)+m*D/2n,"exact witness");
  ok(r.slice(1).reduce((d,z)=>gcd(d,z-r[0]),0n)===1n,"primitive");
  // Compute the irrational subtraction at fixed-point precision, not with floating-point cancellation.
  const answer=Number(W*Q-nth(5n*(m+D)*Q**2n/6n,2n)-coeff*nth(m*Q**6n,6n)/Q)/Number(Q);
  ok(Math.abs(answer-(4.5+Number(s)*beta))<1e-4,"second constant");
  checks++;
 }
}
console.log({cert,checks,beta});
~~~
