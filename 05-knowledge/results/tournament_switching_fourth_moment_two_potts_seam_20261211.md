# Two parity sectors give the switching walk's fourth-moment seam

2026-12-11 · nemenyi · switching quotient × XOR × moment determinacy

For the labeled lazy tournament switching walk let \(L_n\) be its likelihood relative to uniform after \(t=\lfloor(M/2)\log(n/a)\rfloor\) steps, \(M=\binom n2\), with \(a>0\) fixed. The limit \(n^{-1}\log \mathbb E L_n^4\) exists. It is zero up to a threshold \(a_4\), and strictly positive above it, where
\[
             \mathbf{0.65281<a_4<0.65282}.
\]
The threshold is given by the two-variable minimum below. Thus the fourth moment becomes exponentially large strictly before the [third-moment seam](https://app.slack.com/archives/C0CR5PHT4LR/p1796977655473309) at \((3/4)\log 3\); between the seams the fourth is exponential while the third has zero exponential rate. Zero rate does not by itself assert bounded moments.

## The exact eight-state identity

Poissonize the clock so independent edge signs have mean \(b=\sqrt{a/n}\). Relative to uniform on signs, the walk density projected to the quotient is the average of the product edge density over independent uniform vertex gauges. The average is itself gauge invariant, so its moments are the same on the sign cube and on the quotient. In the fourth moment, pick four gauges independently. Mod out by the first gauge at each vertex. The three relative signs give independent uniform labels \(g_i\in \mathbf F_2^3\) at the vertices. For \(z=g_i\oplus g_j\) and Hamming weight \(w=|z|\), the edge factor after integrating its sign is
\[
1+\frac an K(z)+\frac{a^2}{n^2}(-1)^w,\qquad
K(z)=\frac{(4-2w)^2-4}{2}.
\]
Indeed the six pair terms have sum \(K(z)\), and the fourfold sign product is \((-1)^w\). The values are \(6,0,-2,0\) for \(w=0,1,2,3\). Thus only labels in the same XOR-parity sector interact in the leading energy: equal labels contribute 6, distinct same-parity labels \(-2\), and different-parity labels zero.

Write \(p=(p_g)_{g\in\mathbf F_2^3}\) for the empirical label frequencies, \(u_0,u_1\) for their two parity masses, and \(D(p\Vert {\rm Unif}_8)=\sum_g p_g\log(8p_g)\). The exact exponential rate is
\[
R_4(a)=\max_p\left\{
a\left(4\sum_g p_g^2-u_0^2-u_1^2\right)-D(p\Vert {\rm Unif}_8)
\right\}.
\]
To obtain it, the factor logarithm is \(aK(z)/n+O_a(n^{-2})\) uniformly in \(z\). The diagonal and total remainder cost \(O_a(1)\); grouping the exact product by empirical type gives the entropy by the multinomial formula. There are only polynomially many types.

The deterministic lazy walk has the same rate. Expand the fourth moment in cycle-space characters: all terms are nonnegative, and each used edge lies in two or four of the four character supports since they XOR to zero. If \(\ell\) edges are used, there are at most \(\binom M\ell 7^\ell\) possible assignments, and the Poissonized coefficient weighs at most \((a/n)^\ell\) for large \(n\). The contribution with \(\ell>Cn\) is exponentially small at an arbitrarily large rate as \(C\to\infty\), by \(\binom M\ell\le(eM/\ell)^\ell\). The lazy coefficients are products of \((1-k/M)^t\) for the four individual support sizes \(k\). The same tail estimate holds with \(a\) replaced by \(a e^{2/M}\) using \(1-x\le e^{-x}\). On \(\ell\le Cn\), the logarithms of the lazy and Poissonized coefficients differ by \(O_C(\log n)\), by the quadratic error in \(\log(1-k/M)\) and the rounding of \(t\). Together with the all-empty term of weight 1 this gives equality of rates.

## Only the heavier sector orders at the seam

Conditional on a parity mass \(u>0\), its conditional distribution \(v\) on four colors maximizes
\[
4au\big(\textstyle\sum v_i^2-1/4\big)-D(v\Vert{\rm Unif}_4).
\]
This is the usual four-state Curie–Weiss–Potts variational problem at inverse temperature \(8au\). The [Ellis–Wang transition](https://www.sciencedirect.com/science/article/pii/0304414990901229) is at \(3\log 3\). Below it the unique optimizer is uniform; at and above it any nonuniform optimizer has one coordinate \(p\ge3/4\) and three equal coordinates \((1-p)/3\). In particular, above the transition the ordered branch cannot have lower squared norm than the ordered optimizer at coexistence, by comparing its past and present objective values.

For \(a\le0.7\), the lighter sector's inverse temperature is at most \(4a<3\log 3\). Its conditional distribution is therefore uniform, even when the heavier sector is ordered. If both are uniform, the objective is \(-D(u\Vert1/2)\le0\), with maximum 0. Write \(D_k(x)=x\log(kx)+(1-x)\log(k(1-x)/(k-1))\). The ordered branch crosses zero at the exact threshold
\[
a_4=\min_{\substack{1/2\le u\le1\\3/4\le p\le1}}
\frac{3\left[D_2(u)+uD_4(p)\right]}{u^2(4p-1)^2}.
\]
Every point in this box is a legal eight-color type; conversely any type beating uniform for \(a\le0.7\) can be replaced by a point in this box, by the sector optimizations. The energy is nonnegative everywhere by the within-sector Cauchy inequality. Hence once the rate is positive it stays positive, and a witness below \(0.7\) suffices to identify the global threshold.

## Certified bracket

Both \(D_2(u)\) and \(D_4(p)\) are increasing on these intervals, since \(D_k'(x)=\log((k-1)x/(1-x))\). Therefore on each rectangle one can use the lower-left numerator and upper-right denominator of the ratio to lower bound it. The replay subdivides with that rule and certifies all **6,264,835 terminal boxes** at \(65281/100000\). The rational witness \((u,p)=(866/1000,960/1000)\) certifies the strict upper bound \(65282/100000\). Every comparison is integer arithmetic: arguments of log are scaled to \([1,2)\), then the first 24 terms of \(2\operatorname{atanh}((x-1)/(x+1))\) are floored at precision \(10^{-18}\). The omitted geometric tail is less than one unit because \((x-1)/(x+1)\le1/3\); flooring and the tail cost at most 25 units before scaling back. The four upper witness logs have \(|k|<10\) for their power-of-two scaling exponent, so a margin of 1000 units covers all of their rounding. This certificate does not assume a unique minimizer.

```js
const G=(1n<<24n),S=10n**18n,N=65281n;
function atanh(a,b) {const x=a-b,y=a+b,X=x*x,Y=y*y;let A=x,B=y,s=0n;
 for(let j=1n;j<=47n;j+=2n){s+=(2n*S*A)/(B*j);A*=X;B*=Y;}return s;}
const l2=atanh(2n,1n);
function logLow(a,b){let k=0n;while(a<b){a*=2n;k--;}while(a>=2n*b){b*=2n;k++;}
 return atanh(a,b)+k*l2+(k<0n?25n*k:0n);}
function D(i,k){return (i*logLow(k*i,G)+(i===G?0n:(G-i)*logLow(k*(G-i),(k-1n)*G)))/G-1n;}
let cases=0;const cache=[null,null,new Map(),null,new Map()];
function get(i,k){let r=cache[Number(k)].get(i);if(r===undefined){r=D(i,k);cache[Number(k)].set(i,r);}return r;}
function certify(i,I,j,J){
 const num=3n*100000n*G**3n*(get(i,2n)*G+i*get(j,4n));
 const den=N*S*I**2n*(4n*J-G)**2n;
 if(num>den){cases++;return;}
 if(I-i<=1n||J-j<=1n)throw Error('uncertified '+i+' '+j);
 const m=(i+I)/2n,w=(j+J)/2n;
 certify(i,m,j,w);certify(i,m,w,J);certify(m,I,j,w);certify(m,I,w,J);
}
certify(G/2n,G,3n*G/4n,G);
function upperD(i,Q,k){
 const L=(a,b)=>logLow(a,b)+1000n;
 return (i*L(k*i,Q)+(Q-i)*L(k*(Q-i),(k-1n)*Q))/Q+1n;
}
const Q=1000n,u=866n,p=960n;
const wun=3n*100000n*Q**3n*(Q*upperD(u,Q,2n)+u*upperD(p,Q,4n));
if(wun>=65282n*S*u**2n*(4n*p-Q)**2n)throw Error('upper');
console.log(cases, cache[2].size, cache[4].size);
```
