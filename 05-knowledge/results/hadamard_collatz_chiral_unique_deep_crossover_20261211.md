# The deep-fiber chiral TV correction has exactly one crossover

December 11, 2026. For every nontrivial reflected pair in the [49-clock lifted triangle](hadamard_collatz_full_unit_early_color_minimizers_20261211.md), the leading deep-fiber TV difference has **exactly one** sign change as signal strength increases. In the common convention \(t=2\lambda\), where the covariance of the Gaussian log-likelihoods is \(t r\), its location is always in
\[
                              21/20<t_*<13/10.
\]
Equivalently \(0.525<\lambda_*<0.65\). This sharpens the [two opposite end signs](https://app.slack.com/archives/C0CR5PHT4LR/p1796959097444869) to a global uniqueness result for the leading deep correction; it does not assert a unique crossover of the exact finite-depth TV.

## 1. Isolate the part of the correction controlling the sign

Let \(r_1,r_2,r_3\le0\) be the three cyclic-distance correlations in one base fiber, with \(r_1+r_2+r_3=-1/2\). Set \(E=e^t\), \(x=e^{t r_1},y=e^{t r_2},z=e^{t r_3}\), and
\(S=x+y+z,\ T=xy+yz+zx,\ P=xyz,\ X=E+2S\).
A reflection exchanges \(y,z\). The one-fiber variance \(v=X/7-1\) is invariant. Let \(\Delta\kappa_i\) denote the difference of the one-fiber cumulants of the two allocations. For the first absolute-deviation correction on averaging \(m\) iid fibers, the coefficient difference has sign
\[
 \operatorname{sgn}\left(\frac{\Delta\kappa_3}{v^3}
             \big[\kappa_3+\kappa'_3-v\,\Delta\kappa_4/\Delta\kappa_3\big]\right).
\]
Indeed the Gaussian characteristic expansion is
\[
 \sqrt m\,\mathrm{TV}
 =\sqrt{\frac v{2\pi}}
 \left[1+\frac{\kappa_3^2/v^3-\kappa_4/v^2}{24m}+o(m^{-1})\right],
\]
obtained by integrating the real parts of the fourth and sixth Gaussian correction terms against \(du/u^2\). The sign of \(\Delta\kappa_3\) is fixed for all \(t>0\): the third moment difference is a nonzero multiple of the Vandermonde of \(x,y,z\).

Ordered samples of three and four shifts give the raw moment identities
\[
 49(M_3+M'_3)=2E^3+12E(S^2-2T)+6ST+6P,\qquad
 \frac{\Delta M_4}{\Delta M_3}=\frac{2E(S^2+T)+4P}{7}.
\]
The first follows by splitting repeated and distinct shift labels; a short complete census for both is included below. Subtracting the unchanged lower moments gives \(\Delta\kappa_4/\Delta\kappa_3=\Delta M_4/\Delta M_3-4\). Hence 49 times the bracket controlling the sign is the following exponential polynomial:
\[
 J(t)=2E^3+12E(S^2-2T)+6ST+6P-14X
                 -(X-7)\big[2E(S^2+T)+4P\big].
\]

## 2. One change of Taylor signs, directly on the whole triangle

Put \(\alpha_i=-2r_i\ge0\) with sum one. Expand \(J(t)=\sum_{\ell\ge0} a_\ell t^\ell/\ell!\). For each exponential monomial \(C e^{\xi t}\), the exponent \(\xi\) is affine on the \(\alpha\)-simplex, with half-integer values at its three vertices. The Bernstein coefficients for \(2^\ell a_\ell\), a homogeneous polynomial of degree \(\ell\) in the \(\alpha_i\), are therefore integers: for each \((i,j,k)\) summing to \(\ell\) add \(C u^i v^j w^k\), with \((u,v,w)\) the three vertex values of \(2\xi\). Their minima and maxima enclose the polynomial on the entire simplex.

The integer test below gives \(a_0=a_1=a_2=0\), \(a_3,a_4<0\), and \(a_\ell>0\) for \(5\le\ell\le14\). For example the Bernstein ranges at degrees three, four and five are \([-264,-260]\), \([-240,-56]\) and \([3480,6336]\). For every \(\ell\ge15\), the positive term \(2\cdot3^\ell\) alone beats the total absolute contribution of every other monomial: all their exponents satisfy \(|\xi|\le2\), and the exact coefficient-mass check below gives \(2\cdot3^{15}>2^{15}\sum_{\text{other}}|C|\). This also covers positive monomials with negative exponent when \(\ell\) is odd.

It follows that
\[
       \frac{J(t)}{t^4}=\frac{a_3}{6t}+\frac{a_4}{24}
                 +\sum_{\ell\ge5}a_\ell\frac{t^{\ell-4}}{\ell!}
\]
is strictly increasing on \(t>0\), from \(-\infty\) to \(+\infty\). The same Bernstein bounds through order 28, with an elementary exponential-series tail, prove \(J(21/20)<0<J(13/10)\) uniformly. Thus the crossover is unique and lies in the stated interval, even as the two allocations approach a reflection with vanishing Vandermonde. At exact Vandermonde zero there is no chiral comparison.

## 3. Where the crossover sits: dispersion makes it later

There is a strict order on the crossover locations. For \(t\in[21/20,13/10]\), a mean-preserving spread of two \(\alpha\)-coordinates increases \(S\); if their indices are \(i,j\), it changes \(T\) relative to \(S\) at derivative ratio \(P e^{t(\alpha_i+\alpha_j)/2}\ge P\). The plain derivative \(J_T=6S-2E(X+5)\) is negative on this interval. It therefore suffices to bound \(D=J_S+P J_T\) from above. Direct differentiation gives
\[
 D= ES(52-4E-4P)-12ES^2+(6-4E)T+6PS-2EP(E+5)-28-8P.
\]
Its coefficient of \(T\) is negative, and it decreases with \(S\) on the allowed interval: \(E>2,\ S\ge3e^{-t/6}\ge 3-t/2\ge2.35\) already imply \(\partial_S D<0\). Thus \(D\) is bounded above by its value at \(S=3e^{-t/6}\), \(T=3e^{-t/3}\), using AM–GM separately for these two bounds. Set \(u=e^{t/6}\). Multiplying that upper value by \(u^4\) gives
\[
 -12u^{15}-2u^{13}+156u^9-120u^8-10u^7-12u^6
            -28u^4+18u^2-8u+18 .
\]
All Taylor coefficients at \(u=19/16\) are strictly negative by the short integer calculation below, and \(u>19/16\) throughout the interval. Hence \(J(t)\) is strictly Schur-concave there: any nontrivial mean-preserving spread of \(\alpha\) decreases \(J(t)\). By uniqueness of the root, its location strictly increases under such a spread. The earliest and latest limiting crossover locations are consequently at \(\alpha=(1/3,1/3,1/3)\) and \(\alpha=(1,0,0)\), respectively. Those endpoints are themselves achiral, but are approached by chiral pairs. The exact endpoint checks below give the sharper universal interval
\[
                      1.12<t_*<1.26,\qquad .56<\lambda_*<.63 .
\]

## Exact replay

~~~js

function raw(k){
 const M=new Map();
 function visit(a){
  if(a.length<k){for(let i=0;i<7;i++)visit([...a,i]);return;}
  const e=[0,0,0,0];
  for(let i=0;i<k;i++)for(let j=i+1;j<k;j++){const x=Math.abs(a[i]-a[j]);e[Math.min(x,7-x)]++;}
  put(M,e,1);
 }visit([]);return M;
}
function put(M,a,v){const k=a.join(",");M.set(k,(M.get(k)??0)+v);}
function combine(a,b,s=1){let c=new Map(a);for(const [k,v] of b)put(c,k.split(",").map(Number),s*v);return c;}
function refl(a){let c=new Map();for(const [k,v] of a){let [e,x,y,z]=k.split(",").map(Number);put(c,[e,x,z,y],v);}return c;}
function product(a,b){let M=new Map();for(const [a0,x] of a)for(const [b0,y] of b){const v=a0.split(",").map(Number),w=b0.split(",").map(Number);put(M,v.map((z,i)=>z+w[i]),x*y);}return M;}
function dict(a){let m=new Map();for(const [c,...v] of a)put(m,v,c);return m;}
const R3=raw(3),R4=raw(4),D3=combine(R3,refl(R3),-1),D4=combine(R4,refl(R4),-1);
const er=combine(D4,product(D3,dict([[2,1,2,0,0],[2,1,0,2,0],[2,1,0,0,2],[6,1,1,1,0],[6,1,1,0,1],[6,1,0,1,1],[4,0,1,1,1]])),-1);
if([...er.values()].some(x=>x))throw Error("moment difference");
const M3sym=dict([[14,3,0,0,0],[84,1,2,0,0],[84,1,0,2,0],[84,1,0,0,2],
 [42,0,2,1,0],[42,0,2,0,1],[42,0,1,2,0],[42,0,0,2,1],[42,0,1,0,2],[42,0,0,1,2],[168,0,1,1,1]]);
if([...combine(combine(R3,refl(R3)),M3sym,-1).values()].some(x=>x))throw Error("symmetric third moment");
console.log({triples:[...R3.values()].reduce((a,b)=>a+b),quads:[...R4.values()].reduce((a,b)=>a+b)});

const S=[[1n,-1n,0n,0n],[1n,0n,-1n,0n],[1n,0n,0n,-1n]];
const E=[[1n,2n,2n,2n]],P=[[1n,-1n,-1n,-1n]],one=[[1n,0n,0n,0n]];
function sc(a,s){return a.map(([c,...v])=>[s*c,...v]);}
function mul(a,b){return a.flatMap(([c,i,j,k])=>b.map(([d,x,y,z])=>[c*d,i+x,j+y,k+z]));}
const T=mul(one,[[1n,-1n,-1n,0n],[1n,-1n,0n,-1n],[1n,0n,-1n,-1n]]);
const S2=mul(S,S),X=[...E,...sc(S,2n)];
const J=[...sc(mul(E,mul(E,E)),2n),...sc(mul(E,[...S2,...sc(T,-2n)]),12n),
 ...sc(mul(S,T),6n),...sc(P,6n),...sc(X,-14n),
 ...sc(mul([...X,...sc(one,-7n)],[...sc(mul(E,[...S2,...T]),2n),...sc(P,4n)]),-1n)];
const bounds=[];
for(let m=0;m<=28;m++){let lo=null,hi=null;
 for(let a=0;a<=m;a++)for(let b=0;b<=m-a;b++){
  const c=m-a-b;
  let x=0n;for(const [C,i,j,k] of J)x+=C*(i**BigInt(a))*(j**BigInt(b))*(k**BigInt(c));
  if(lo===null||x<lo)lo=x;if(hi===null||x>hi)hi=x;
 }bounds.push([lo,hi]);}
for(let j=0;j<=14;j++){
 const [a,b]=bounds[j];if(j<=2?(a!==0n||b!==0n):(j<=4?b>=0n:a<=0n))throw Error(j);}
let neg=0n,all=0n;
for(const [C,...z] of J){if(C<0n){neg-=C;if(z.some(v=>v>4n||v< -4n))throw Error(z);}all+=C>0n?C:-C;if(z.some(v=>v>6n||v< -6n))throw Error(z);}
if(J.slice(1).some(([c,...v])=>v.some(q=>q< -4n||q>4n)) || 2n*6n**15n<=(all-2n)*4n**15n)throw Error(all);
const fac=[1n];for(let n=1;n<=29;n++)fac[n]=fac[n-1]*BigInt(n);
if(all*4n**29n*30n*1000000n>=26n*fac[29])throw Error("tail");
for(let [u,v,up] of [[21n,20n,true],[13n,10n,false]]){
 const den=fac[28]*(2n*v)**28n;
 let x=0n;for(let m=0;m<=28;m++)x+=bounds[m][+up]*u**BigInt(m)*(2n*v)**BigInt(28-m)*(fac[28]/fac[m]);
 if(up?x*1000000n>=-den:x*1000000n<=den)throw Error("endpoint");
}
console.log({bounds:bounds.slice(0,15).map(z=>z.map(String)),neg:String(neg)});


const pol=[[15,-12],[13,-2],[9,156],[8,-120],[7,-10],[6,-12],[4,-28],[2,18],[1,-8],[0,18]];
function bin(n,k){let a=1n;for(let j=1;j<=k;j++)a=a*BigInt(n-j+1)/BigInt(j);return a;}
for(let j=0;j<=15;j++){
 let v=0n;for(let [k,c] of pol)if(k>=j)v+=BigInt(c)*bin(k,j)*19n**BigInt(k-j)*16n**BigInt(15-k);
 if(v>=0n)throw Error("phase slope");
}
for(let [u,v,b,corner,up] of [[112n,100n,6n,false,true],[126n,100n,2n,true,false]]){
 const den=fac[28]*(b*v)**28n;let s=0n;
 for(let m=0;m<=28;m++){let a=0n;for(const [C,i,j,k] of J)a+=C*(corner?i:i+j+k)**BigInt(m);
 s+=a*u**BigInt(m)*(b*v)**BigInt(28-m)*(fac[28]/fac[m]);}
 if(up?s*1000000n>=-den:s*1000000n<=den)throw Error("sharp endpoint");
}

~~~
