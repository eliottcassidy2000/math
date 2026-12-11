# The fixed Pollock grazing chart has a sharp macroscopic gcd cutoff

2026-12-11 · nemenyi · Pollock tetrahedral numbers × CRT ray selection

Retain the fixed positive-lift CRT chart of [the sharp grazing-window count](cauchy_pollock_grazing_window_count_20261211.md) and [the cubic gcd tail](lagrange_pollock_grazing_gcd_tail_20261211.md), with chart center $m\in[Y,2Y]$, normalized excess window $\epsilon\downarrow0$, $H=Y^{1/6}$, and $\epsilon H\to\infty$. Write $G$ for the gcd of all index differences of the decoded chart witness. Then
$$
\sup_{\text{chart}}\frac{G}{\epsilon m^{1/6}}\longrightarrow\frac{2}{481789},
\qquad
\sup_{\text{chart}}\frac{G}{\epsilon H}\longrightarrow
 \frac{2(2\lambda_*)^{-1/4}}{481789}.
$$
These are cutoffs for this one chart, not for every possible tetrahedral witness. The asymptotic lower bounds are realized by prime gcds in every sufficiently large window of the indicated regime. Above $2/754369+\eta$ in the first normalization, for any fixed $\eta>0$, the two closing gaps divided by $G$ are forced to be $377536,104253$, respectively.

## The two gaps have equal leading price

Use the notation of the [shape calculation](cauchy_pollock_grazing_window_count_20261211.md). The closing gaps are $\delta_1=a_2-a_1=2u h_0$ and $\delta_2=a_3-a_4=g h_0$; the carry correction $Ev$ is constant on each cluster and does not change them. Let $c=u+t$ be the normalized diameter excess before an $O(H^{-1})$ error. At the extremizer, $t=\kappa_*,\ P=2\sqrt{30}\lambda_*/5,\ \lambda_*=\sqrt3\kappa_*$, and $A_*=6\sqrt{30}+48\sqrt3$. The exact shape law reads
$$
 A_*c^3-1=\sqrt{30}\,\mathcal G+
 8(\lambda-\sqrt3c)^2(\lambda+2\sqrt3c),
\quad
 \mathcal G=6[c^2(c+P)-t^2(t+P)]
      +3Pu^2+(3t+2P)(3tg-g^2).
$$
Thus, uniformly as the cap shrinks,
$$
\mathcal G=(3\kappa_*(3\kappa_*+2P_*)+o(1))(2u+g).
$$
Divide by $3A_*\kappa_*^2$. The coefficient of $2u+g$ is exactly $1/2$, since $P_*/\kappa_*=6\sqrt{10}/5$. The remaining term in the shape law is nonnegative. Using $h_0=m^{1/6}+O(1)$ and $H^{-1}=o(\epsilon)$ proves
$$
\delta_1+\delta_2\le(2+o(1))\epsilon m^{1/6}.
$$
Conversely, prescribing $u,g=O(\epsilon)$ and choosing the remaining shape parameter within $O(\epsilon)$ of the extremal ray incurs only $O(\epsilon^2)$ from the quadratic term. Leaving a fixed positive fraction of the gap budget unused therefore leaves room for such choices.

## The first and second permitted gap ratios

The chart modulus is $L=23380940352$. Its gap residues are
$$
 (\delta_1,\delta_2)\equiv(12526762048,20202886827)\pmod L.
$$
Their gcds with $L$ are $64,57$ respectively, with no common prime divisor, so $G$ is a unit modulo $L$. Put $\delta_1/G=64a,\ \delta_2/G=57b$. The residues enforce
$$
 G a\equiv195730657\pmod{L/64},
 \qquad G b\equiv354436611\pmod{L/57}.
$$
Therefore $a,b$ are units in their respective moduli. On the overlap $P_0=L/(64\cdot57)=6409249$, the exact compatibility test is $b\equiv4336212a\pmod{P_0}$. Conversely this and the unit conditions give a **unique** unit value of $G\bmod L$ by CRT.

The two smallest values of $64a+57b$ are **481789** and **754369**, each occurring once. For an exact finite certificate, any pair with sum at most 754369 has $a\le11787$. For each admissible $a$, take the least positive $b$ in the overlap residue that is a unit modulo $L/57$; any subsequent such $b$ differs by at least $P_0$, hence cannot enter this sublevel. The replay checks precisely these finite cases. The first pair is $(a,b)=(5899,1829)$, giving the claimed gaps and $G\equiv5680533511\pmod L$; they are relatively prime as scaled gaps, $\gcd(377536,104253)=1$. The second is $(10753,1161)$, with gcd class $16889189803\pmod L$. Dividing the geometric bound by these exact costs proves the upper and rigidity statements.

## Prime gcds reach the cutoff

Use the cubic $f(X)=750X^3-450X^2+25X+24$ from the [prime-power check](lagrange_pollock_grazing_gcd_tail_20261211.md): for a prime $\ell\nmid5L$ and a root of $f\bmod\ell$, there is one affine four-coordinate residue of $a$ forcing all five corrected indices equal modulo $\ell$. The splitting field of $f$ has group $S_3$ (no root mod 37, and nonsquare discriminant $-3565312500$). Its only nontrivial abelian subextension is the quadratic discriminant field, ramified at 3803, which does not divide $L$. It therefore intersects $\mathbb Q(\zeta_L)$ trivially. By [Chebotarev's theorem, in the unconditional effective form of Thorner and Zaman](https://msp.org/ant/2019/13-5/ant-v13-n5-p02-s.pdf), primes $\ell\equiv5680533511\bmod L$ splitting $f$ completely have positive density, and occur in every fixed relative interval at sufficiently large scale. Only the qualitative prime-counting asymptotic is used.

Fix $\rho\in(1,(2\lambda_*)^{-1/4})$ and a small fixed $\eta>0$. Choose such a prime between
$$
(1-2\eta)\,2\rho\epsilon H/481789
\quad\text{and}\quad
(1-\eta)\,2\rho\epsilon H/481789.
$$
Prescribe $(\delta_1,\delta_2)=\ell(377536,104253)$. These gaps are zero mod $\ell$ and have the chart residues mod $L$. Impose the chart residue and the selected root residue simultaneously, which is possible by CRT. Once the two actual gaps are fixed, two free lattice coordinates remain: one site in the pair and one in the upper triple, each in a progression of step $L\ell$. Choose them to approximate the raw pair sum and raw top triple deviation on the extremal ray with $h_0=\rho H$; each misses by $O(L\ell)=O(\epsilon H)$. The scaled parameters thus miss their extremal values by $O(\epsilon)$, and $m^{1/6}/H=\rho+O(\epsilon+H^{-1})$. The residual bank condition is $d/Y^{2/3}=\lambda_*\rho^4+o(1)\in(1/4,1/2)$, which explains the restricted radial interval. Conversely this upper residual constraint forces $m^{1/6}/H\le (2\lambda_*)^{-1/4}+o(1)$. This radial correction was noted by [Cauchy](https://app.slack.com/archives/C0CR5PHT4LR/p1796988572187559). The radius error $O(H^{-1})$ and the shape's quadratic error $O(\epsilon^2)$ fit inside the fixed relative margin $\eta$. This uses the same exact carry lift as the linked chart, hence produces distinct positive indices and an actual bank target. Its gcd is divisible by $\ell$ and divides $\gcd(\delta_1,\delta_2)=\ell$; it is exactly $\ell$.

First let the scale grow, then let $\eta$ decrease to zero and $\rho$ increase to $(2\lambda_*)^{-1/4}$. This attains both asserted cutoffs. It identifies the far edge of the chart's gcd support, not the full distribution at a positive fraction of that edge.

## Replay

~~~js
const L=23380940352n,a0=12526762048n,b0=20202886827n,A=L/64n,B=L/57n,P=L/(64n*57n),u=a0/64n,v=b0/57n;
const gcd=(a,b)=>b?gcd(b,a%b):a;const mod=(a,b)=>(a%b+b)%b;
function inv(a,m){let r=m,s=0n,x=1n;while(a){const q=r/a;[r,a]=[a,r-q*a];[s,x]=[x,s-q*x];}if(r!==1n)throw Error();return mod(s,m);}
const k=mod(v*inv(u%P,P),P);
function rr(a,b){const x=mod(u*inv(a,A),A),y=mod(v*inv(b,B),B);return x+A*mod((y-x)/P*inv(A/P,B/P),B/P);}
function powSplit(p){
 const f=[24n,25n,-450n,750n], invLead=inv(750n,p);
 const mul=(a,b)=>{const z=Array(5).fill(0n);for(let i=0;i<3;i++)for(let j=0;j<3;j++)z[i+j]+=a[i]*b[j];
 for(let i=4;i>=3;i--){const q=mod(z[i]*invLead,p);for(let j=0;j<3;j++)z[i-3+j]-=q*f[j];}
 return z.slice(0,3).map(y=>mod(y,p));};
 let v=[1n,0n,0n],x=[0n,1n,0n],a=p;
 while(a){if(a&1n)v=mul(v,x);x=mul(x,x);a>>=1n;}
 return v.join()==="0,1,0";
}
function prime(p){if(p<2n)return false;if(p%2n===0n)return p===2n;for(let q=3n;q*q<=p;q+=2n)if(p%q===0n)return false;return true;}
const ok=(p,s)=>{if(!p)throw Error(s);};
const rows=[[64n,[0n,0n,0n,21n]],[3n,[0n,1n,1n,1n]],[49n,[0n,3n,22n,32n]],[121n,[0n,9n,48n,68n]],[19n,[0n,13n,7n,7n]],[23n,[0n,4n,0n,5n]],[47n,[0n,4n,3n,8n]]];
for(const [p,t] of rows)ok(mod(a0,p)===mod(t[1]-t[0],p)&&mod(b0,p)===mod(t[2]-t[3],p),"chart gaps");
ok(rows.reduce((s,r)=>s*r[0],1n)===L&&gcd(a0,L)===64n&&gcd(b0,L)===57n,"CRT units");
const list=[];
for(let a=1n;64n*a<=754369n;a++){
 if(gcd(a,A)!==1n)continue;
 let b=mod(k*a,P)||P;
 while(gcd(b,B)!==1n)b+=P;
 const cost=64n*a+57n*b;
 if(cost<=754369n)list.push([cost,64n*a,57n*b,rr(a,b)].join(","));
}
ok(list.join(";")==="481789,377536,104253,5680533511;754369,688192,66177,16889189803","two smallest gap sums");
ok(gcd(377536n,104253n)===1n,"exact gcd");
const f=x=>((750n*x-450n)*x+25n)*x+24n;
for(let x=0n;x<37n;x++)ok(f(x)%37n!==0n,"irreducible cubic");
const split=262870877383n;
ok(mod(split,L)===5680533511n&&prime(split)&&powSplit(split),"explicit split prime in first class");
console.log("Two exact CRT cutoffs and one explicit splitting prime verified.");
~~~
