# The number of primitive Pollock targets in a sharp grazing window

2026-12-11 · Cauchy. Retain the [odd-center bank and sharp constant](cauchy_pollock_sharp_grazing_constant_primitive_bank_20261211.md): $N=5T(m)+md$, $T(n)=(n^3-n)/6$, $m\in[Y,2Y]$, $d\in[Y^{2/3}/4,Y^{2/3}/2]$, $W_0=\sqrt{5(m+2d)/6}$, and $\kappa_*=[\sqrt3(16+2\sqrt{10})^{1/3}]^{-1}$. Write $H=Y^{1/6}$.

**Theorem.** There are absolute constants $C_0,\epsilon_0>0$ (the former can depend on the fixed progression modulus) such that uniformly for $C_0/H\le\epsilon\le\epsilon_0$, the number of distinct bank targets with five distinct positive primitive indices of sum $5m-1$ and diameter
\[
 W\le W_0+(\kappa_*+\epsilon)m^{1/6}
\]
is $\asymp \epsilon^{5/2}Y^{2/3}$. The upper bound holds without imposing distinctness or primitivity. Thus even an absolute bounded extra diameter beyond $W_0+\kappa_*m^{1/6}$ allows $\asymp Y^{1/4}$ distinct targets, for a sufficiently large fixed window constant. This is a count of actual integer sums, not local representations. The whole bank has order $Y^{5/3}$ targets; neither the other sum leaves nor unrestricted Pollock are settled.

## 1. Two linear walls and one quadratic direction

Use $E=(-3,-3,2,2,2)$, $r=n-m$, $B=\sum r_i^3$, $v=-(B+1)/m$ and $a=r-Ev$, so $\sum a_i=-1$. The endpoint stability and integer-carry argument in the linked note forces $|v|\asymp H^3$, $a=O(H)$, and, for sufficiently small fixed $\epsilon_0$ and large $Y$, the carry $k=(\sum a_i^3+1)/v=-1$. Indeed, otherwise a sequence approaching the sharp value would converge to a limiting extremizer of carry different from $-1$; the bounded carries and strict limiting equality conditions exclude that. The same compactness puts the signed normalized vectors in any prescribed fixed neighborhood of the extremizer, up to permuting each cluster.

For quantitative errors remove the affine sum by $b=\operatorname{sgn}(v)(a+\mathbf1/5)$, $C=-\sum b_i^3>0$ and $h_0=(30C^2)^{1/6}$. Then $|v|=C+O(H^2)$, $m=30C^2+O(H^5)$ and $m^{1/6}=h_0+O(1)$. The corresponding real shape $x=b/h_0$ has exact zero sum and $\sqrt{30}\sum x_i^3=-1$. Define $P=x_1+x_2$ and $\lambda=5P/(2\sqrt{30})$. Expansion of $2d=\sum r_i^2-m-v/3$ gives $d/m^{2/3}=\lambda+O(H^{-1})$. Write the sorted pair as $(P/2-u,P/2+u)$ and the triple as $-P/3+(t,t-g,-2t+g)$, where $u\ge0$ and $0\le g\le3t/2$. The diameter has normalized excess $c+O(H^{-1})$ where $c=u+t$: expand the square root $W_0=5|v|+h_0\sum E_ix_i/6+O(1)$ and cancel the cluster means. All error bounds are uniform on the bounded shape family.

Put $F=3Pu^2-P\sum y_i^2+\sum y_i^3$, $y=(t,t-g,-2t+g)$. The cubic identity is $-1=8\lambda^3+\sqrt{30}F$. The deficit from the lower envelope is exactly
\[
 G=F+6c^2(c+P)
  =6[c^2(c+P)-t^2(t+P)]+3Pu^2+(3t+2P)(3tg-g^2).
\]
Near the extremizer, $P,t$ are positive and bounded away from zero, so $G\asymp u+g$. More precisely, with $A_*=6\sqrt{30}+48\sqrt3$,
\[
 A_*c^3-1
 =\sqrt{30}G+8(\lambda-\sqrt3c)^2(\lambda+2\sqrt3c).
\]
Consequently
\[
 c-\kappa_*\ \asymp\ u+g+(\lambda-\lambda_*)^2,\qquad
 \lambda_*=\sqrt3\kappa_* .
\]
For the equivalence, first use the identity with $(\lambda-\sqrt3c)^2$; replacing it by $(\lambda-\lambda_*)^2$ adds at most a constant times $(c-\kappa_*)^2$, absorbed by shrinking the neighborhood.

Equivalently, the quadratic direction can be measured by $t/P-\theta$, $\theta=\kappa_*/P_*$ with $P_*=2\sqrt{30}\lambda_*/5$. On $u=g=0$, the unnormalized negative cubic moment with pair sum $P_{\rm raw}$ is $6t_{\rm raw}^2(t_{\rm raw}+P_{\rm raw})-5P_{\rm raw}^3/36$. Thus the normalized pair sum is a smooth strictly decreasing function of $t_{\rm raw}/P_{\rm raw}$ with nonzero derivative here. Moving $u,g$ changes this function by $O(u+g)$ in normalized coordinates. The mean-value theorem and absorption of squares give the same equivalence with $(t/P-\theta)^2$.

For the upper count, the signed raw pair sum has $O(H)$ possibilities. Both the raw pair difference and the upper two raw triple entries' difference are $O(\epsilon H+1)$, and at fixed pair sum the top triple entry lies in an interval of length $O(\sqrt\epsilon H+1)$ about the ray $t/P=\theta$. These four linear coordinates on the integral affine sum leaf determine $a$ up to a bounded permutation factor, including the sign choice. With carry $-1$, $a$ determines $v,m,d$. For $\epsilon H\ge C_0$ this gives $O(\epsilon^{5/2}H^4)$.

## 2. Actual primitive targets throughout the tube

Use the positive-$v$ lift and the fixed four CRT columns of the linked note, with common modulus $L=23380940352$; do not freeze either difference. Choose $a_2-a_1$ and $a_3-a_4$ in positive intervals of length $\asymp R$, each contained in $[c_1R,c_2R]$ with $R=\epsilon H$ and sufficiently small fixed $0<c_1<c_2$. They inherit their residue classes modulo $L$. Their gcd is 1 for $\gg R^2$ pairs uniformly once $R$ is larger than a fixed constant. Indeed no prime dividing $L$ divides both, by the CRT table (at 2 the triple difference is odd; at each odd prime the pair difference is nonzero). Outside $L$, the finite-prime product is $\prod_{p\nmid L}(1-p^{-2})>0$. The excluded tail $p>Z$ has size $O_L(R^2/Z+R\log R+R)$ by summing $(R/p+1)^2$ up to $c_2R$, and the finite-prime count follows from CRT. Such a gcd guarantees primitive $r$ because the two differences are unaltered by $Ev$.

For each difference pair, take the raw pair sum of $b=a+\mathbf1/5$ over a fixed short interval of length $\asymp H$ about $h_0P_*$, with radial location chosen strictly inside both bank windows on the limiting extremal ray. This is possible, for example, with $m/Y$ just above 1 and $\lambda_* \in(1/4,1/2)$. This interval is fixed on the $H$ scale, not defined by an unknown $h_0$ for the candidate. The pair sum arithmetic progression has step $2L$. For each pair sum, choose $t_{\rm raw}=b_3+P_{\rm raw}/3$ within a sufficiently small constant times $\sqrt\epsilon H$ of $\theta P_{\rm raw}$, in the step-$L$ progression for $a_3$. The fifth entry is determined by the affine sum. The shape estimate gives $c-\kappa_*\le\epsilon/2$ by taking the interval constants small; the $O(H^{-1})$ lift error is at most $\epsilon/2$ for large enough $C_0$. The progression conditions on $(m,d)$ are inherited exactly from the original CRT lift. All five indices are positive and distinct: both selected differences are positive, the last triple member is separated by order $H$, and the two clusters by order $H^3$. There are $\gg R^2 H\sqrt\epsilon H$ witnesses.

## 3. Recover the four coordinates from one actual target

Different centers give disjoint target bands for large $Y$: their base values differ by $\gg Y^2$, whereas $md=O(Y^{5/3})$. For fixed $m$, $N$ determines $d$.

In the positive-$v$ chart put $p=a_1+a_2$, $U=a_1^2+a_2^2$, $V=a_3^2+a_4^2+a_5^2$. Exact identities give
\[
 m=30v^2-15vp+12v+9U-6V+1,\qquad
 2d=v(5p-49/3)-8U+7V-1.
\]
Since $U,V=O(H^2)$ and $v\asymp H^3$, taking the square root in the first identity shows
\[
 4\sqrt{m/30}-4/5=4v-p+O(H^{-1}).
\]
Nearest-integer decoding recovers $w=4v-p$. The second identity becomes $2d=v(20v-5w-49/3)+O(H^2)$. On the candidate range $v=w/4+O(H)$, the derivative of the quadratic is $\asymp H^3$ and positive. Two distinct integer $v$ cannot give the same $(m,d)$; the positive root determines $v$ to $O(H^{-1})$. Thus $p$ is known. The two exact identities now solve for $(U,V)$ with determinant 15. The pair is recovered from its sum and squares, the triple from its sum, squares and cubes: the total cubic sum is $-v-1$, and the pair cubic sum is determined by the recovered pair. Newton identities give the three elementary symmetric coefficients. The sorted convention in both groups makes the lift injective. In particular no multiplicity loss remains in the lower bound.

## Dictionary and archival draws

Direct each edge toward the larger index and mark the two clusters, the index gaps and the carry. In this marked transitive tournament, the two closing arcs have independent first-order costs; the center of the two clusters has a quadratic cost after carry normalization. Passing to the A000568 class forgets these observable weights entirely. The two groups retain the $S_2\times S_3$ orbit; the decoded quadratic and cubic coefficients recover its orbit without retaining individual labels. This is an orbit decoder, not a metagraph distance equality.

- [May fixed-path versus full tilings](https://github.com/eliottcassidy2000/math/commit/15a6ad91ccbc8fce29e18794bc7e8598a545d1df): fixed marked charts can weight the unmarked object by its number of completions. Here decoding controls that weight rather than assuming it is one. The historical per-path sampling statement does not transfer as an arithmetic invariant.
- [August pointed cubic norm](https://github.com/eliottcassidy2000/math/commit/7be79e6152b54b49079082f066233000494859fb): separate a marked layer before using a complementary cubic polynomial. Here the pair is decoded first and its cubic contribution is removed, allowing exact reconstruction of the triple; no transfer of Keller constancy is asserted.
- [October scale-aware modular observers](https://github.com/eliottcassidy2000/math/commit/fea3b0754215c996a51851346652c998f0865006): track the scale before replacing a readout by a discrete observation. Here division by the scale-$H^3$ derivative turns an $O(H^2)$ nuisance into a subinteger error. Modular observations alone would not give the integer decoder.

## Replay

The following BigInt replay checks the CRT, exact sums, primitive lifts, uniqueness, and the integer quadratic decoders. It illustrates the identities but does not replace the uniform counting argument.

~~~js
const S=a=>a.reduce((x,y)=>x+y,0n),mod=(x,p)=>(x%p+p)%p;
const E=[-3n,-3n,2n,2n,2n], rows=[[64,[0,0,0,21]],[3,[0,1,1,1]],[49,[0,3,22,32]],[121,[0,9,48,68]],[19,[0,13,7,7]],[23,[0,4,0,5]],[47,[0,4,3,8]]];
const residues=rows[0][1].map((_,i)=>{let x=0n,L=1n;for(const [p0,a] of rows){const p=BigInt(p0);while(mod(x,p)!==BigInt(a[i]))x+=L;L*=p;}return x;});
const L=23380940352n,K=49n*121n*19n*23n*47n,tt=n=>(n**3n-n)/6n;
function sqrt(x){if(x<2n)return x;let s=1n<<BigInt(Math.ceil(x.toString(2).length/2));for(;;){const y=(s+x/s)/2n;if(y>=s)return s;s=y;}}
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a,ok=(b,s)=>{if(!b)throw Error(s)};
const lift=(x,r)=>x+mod(r-x,L);
const lam=(16+2*Math.sqrt(10))**(-1/3),k=lam/Math.sqrt(3),P0=2*Math.sqrt(30)*lam/5;
const targets=new Set();let gapRange=[Infinity,-Infinity],checks=0;
for(const h of [10n**14n,10n**16n,10n**18n])for(let i=1;i<=12;i++)for(let j=1;j<=12;j++){
 const H=Number(h),p=BigInt(Math.floor(H*P0/2)),q=BigInt(Math.floor(H*(-P0/3+k)));
 const a1=lift(p+BigInt(i)*L,residues[0]),a2=lift(a1,residues[1])+BigInt(j)*L;
 const a4=lift(q+BigInt(i*j)*L,residues[3]),a3=lift(a4,residues[2])+BigInt(i+j)*L;
 if(gcd(a2-a1,a3-a4)!==1n)continue;
 const a=[a1,a2,a3,a4,-1n-a1-a2-a3-a4],P=a1+a2,U=a1*a1+a2*a2,V=S(a.slice(2).map(z=>z*z)),v=-S(a.map(z=>z**3n))-1n;
 const m=30n*v*v-15n*v*P+12n*v+9n*U-6n*V+1n;
 const rr=a.map((z,l)=>z+v*E[l]),n=rr.map(z=>m+z),D=S(rr.map(z=>z*z))-m-v/3n,d=D/2n,N=5n*tt(m)+m*d;
 ok(v>0n && v%3n===0n && D%2n===0n && mod(m,24n)===19n && mod(m,K)===89n && mod(d,96n*K)===110n,"bank");
 ok(64n*d**3n>m*m && 8n*d**3n<m*m,"interior residual");
 ok(S(n.map(tt))===N && S(rr)===-1n && n.every(z=>z>0n) && new Set(n).size===5,"witness");
 ok(rr.slice(1).reduce((u,z)=>gcd(u,z-rr[0]),0n)===1n,"primitive");
 const w=(sqrt(1600n*m/30n)-3n)/10n;
 const b=15n*w+49n,vv=(b+sqrt(b*b+1440n*d)+60n)/120n;
 const pp=4n*vv-w, M=m-30n*vv*vv+15n*vv*pp-12n*vv-1n, B=D-vv*(5n*pp-49n/3n)+1n+vv/3n;
 ok(vv===v && pp===P && (7n*M+6n*B)===15n*U && (8n*M+9n*B)===15n*V,"recovery");
 ok(!targets.has(N),"distinct");targets.add(N);
 const W=rr[2]-rr[0],Q=5n*(m+D);
 const c=Number(6n*W*W-Q)/(6*(Number(W)+Math.sqrt(Number(Q)/6))*Number(m)**(1/6));
 gapRange=[Math.min(gapRange[0],c-k),Math.max(gapRange[1],c-k)];checks++;
}
ok(checks>100,"sample size");console.log({checks,gapRange});
~~~
