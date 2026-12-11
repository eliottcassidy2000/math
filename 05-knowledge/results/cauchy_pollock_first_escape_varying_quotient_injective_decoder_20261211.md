# Varying Pollock’s first-escape quotient: a collision-free exact decoder

The [prior full-bank first-escape construction](cauchy_pollock_first_escape_crt_witnesses_sharp_second_balance_20261211.md) fixed the quotient \(h=1348\) and a single \(k\) in each dyadic interval. Both can vary without losing any targets to collisions. In every sufficiently large dyadic interval \([X,2X]\) the exact same bank contains
\[
 \gg X^{5/18}/(\log X)^2
\]
distinct targets with five distinct positive tetrahedral summands, deficit one, two non-mirror pair centers and index radius
\[
 R=\frac{\sqrt m}{2}+\frac{D}{4\sqrt m}+o(m^{1/6}).
\]
Here \(N=5T(m)+mD/2,\ D\asymp m^{2/3}\); the congruences and the full defect interval are as before. If one permits second-order coefficient \(1/4+\varepsilon\) instead of an asymptotic \(1/4\), the construction gives \(\gg_\varepsilon X^{5/18}\) targets. No prime \(m\) claim or general pointwise coverage is made.

The new ingredient is an **exact inverse for a specified parameter box**. A nearest square reveals a radius sum, one modular read reveals the quotient, and two square roots then distinguish the remaining marks. This certifies membership in the construction, not membership in the set of all Pollock representations.

## Forward chart with four independent marks

Use the identity and CRT rows from the preceding note. Write \(L=192(49\cdot121\cdot19\cdot23\cdot47)\), and choose \((h,k,x,y)\equiv(1348,7071170305,15274816327,2058572858)\bmod L\). In particular \(h\) is always even. Put \(a=hk/2\) and use offsets \(h+a\pm x,h-a\pm y,-1-4h\). Set \(n=x+y,\ j=y-x>0\) and \(F(h)=40h^2+25h+5\). The formulas read
\[
 D=F(h)+knj,\qquad
 m+D-1=n^2+j^2+(hk)^2+20h^2+9h. \tag{1}
\]
These identities are exact; the second cancels the relative difference of the two squared radii. Every polynomial in the original construction is unchanged modulo \(L\) by varying \(h\) in its class, so all its CRT conditions persist.

For a large dyadic target scale let \(\kappa\asymp\log X\), and choose \(k\in[\kappa,2\kappa]\) in its residue class. Choose positive \(x\asymp X^{1/6}\) in its class in a fixed proportion band for which \( (160/3)x^6\) is strictly inside \([X,2X]\). With the residue \(j\equiv y_0-x_0\bmod L\), choose
\[
 j\in\left[\frac{3}{5}\frac{4^{2/3}}{2k}x^{1/3},
           \frac{4}{5}\frac{4^{2/3}}{2k}x^{1/3}\right].
\]
Choose \(h\) in its own class in \([c x^{1/3}/k^2,2c x^{1/3}/k^2]\), with a sufficiently small fixed \(c>0\), independent of all sizes. These intervals obey \(j>hk\), and their lengths grow despite the fixed CRT modulus. As \(X\to\infty\),
\[
 m\sim4x^2,\qquad
 D/m^{2/3}\in[3/5+o(1),4/5+o(1)],\qquad
 h^2k^2=O(x^{2/3}/k^2).
\]
Thus positivity and distinctness from the original construction still hold, now because \(j>hk\) and the four paired endpoints are separated from the singleton. The two centers are neither equal nor mirrors about \(m\). Uniformly \(j>2h\), so the largest absolute offset is \(y+a-h\). The previous square-difference formula remains valid with remainder \(O(h^2k^2+h^2+h+1)=o(m^{2/3})\); \(a-h=o(m^{1/6})\). This retains the sharp radius. If \(k\) is instead a sufficiently large *fixed* integer in its class, the coefficient loss \(1/(2k)\) is small; reducing \(c\) also makes the contribution of \(a-h\) smaller than any prescribed additional fraction of \(D/\sqrt m\).

## Exact inverse, including where the decoding stops

Different nominal centers \(m\) have disjoint large bank shells, so the candidate \(N\) uniquely fixes its bank coordinates \(m,D\) whenever they exist. For parameters in the displayed box, (1) gives
\[
 0\le m+D-1-n^2=O(m^{1/3}/\kappa^2)<2n+1 .
\]
Thus \(n=\lfloor\sqrt{m+D-1}\rfloor\). Also \(0<F(h)<n\), so \(F(h)\) is exactly the least nonnegative residue of \(D\) modulo \(n\). The strict increase of \(F\) for \(h>0\) determines \(h\) uniquely by this residue. Set
\[
 P=h(D-F(h))/n,\qquad
 W=m+D-1-n^2-20h^2-9h.
\]
The two new reads are \(P=j(hk)\) and \(W=j^2+(hk)^2\); hence
\[
 j=\frac{\sqrt{W+2P}+\sqrt{W-2P}}2,\qquad
 hk=\frac{\sqrt{W+2P}-\sqrt{W-2P}}2
\]
using \(j>hk>0\). The unordered pair would otherwise have at most the exchange ambiguity. Dividing by \(h\) gives \(k\), and \((n\mp j)/2\) gives \(x,y\). All steps are exact integer tests. If starting with an arbitrary candidate, reject unless the remainder fits \(F\) at a positive integral \(h\), both radicands are nonnegative squares, the subsequent divisions and parities are valid, and all CRT, interval and positive-witness checks pass. This validates a decoded witness instead of taking a projected residue as proof of one.

Thus distinct parameter choices in the box give distinct targets. There are \(\gg\kappa\) choices of \(k\), \(\gg X^{1/6}\) of \(x\), then \(\gg X^{1/18}/\kappa\) of \(j\) and \(\gg X^{1/18}/\kappa^2\) of \(h\). Multiplication gives \(X^{5/18}/\kappa^2\). Any specified slowly diverging \(\kappa\) with these interval lengths tending to infinity replaces the logarithm. Fixed \(k,c\) give the claimed loss-free count with slightly weaker second coefficient.

There is still a substantial support obstruction: for fixed \(m\), the nearby-square condition alone permits at most \(O(m^{1/2}/\kappa^2+m^{1/6}+1)\) defects in the interval of length \(\asymp m^{2/3}\). Indeed there are \(O(m^{1/6}+1)\) relevant squares, and each permits a subsequent interval of width \(O(m^{1/3}/\kappa^2)\) for \(m+D-1\). A decoder for this chart is not an unrestricted Pollock selector.

## Marked readers and old-session transfers

Ramanujan's mixed Syracuse reading suggests peeling exact leading information and only then decoding the residual. The square and the residue in (1) are genuinely different reads. There is no stochastic transfer or use of the Syracuse guard exponents. Likewise the exact recovery above retains the arithmetic pair-center marks: an unmarked tournament cannot distinguish the exchange of the residual marks \(j,hk\).

- [October almost-regular loop/square census](https://github.com/eliottcassidy2000/math/commit/23b0fdf04f898acafbf6681da68e36c4fa3046ac) suggested isolating a square baseline before classifying the next terms. Here isolation means being inside one physical integer-square gap, not measuring a fitted correction.
- [July first-window threshold audit](https://github.com/eliottcassidy2000/math/commit/bb7316e907ce0a1e2c37bc26b2b7d237abfc17d5) suggested stating the exact width condition behind a decoding step. Here it is the explicit inequality between the correction and \(2n+1\).
- [October binary information and class-group inverse pairs](https://github.com/eliottcassidy2000/math/commit/96f27780cab7b19d2f9e6094c073343b57c06b8d) suggested identifying a residual involution before counting. Here the involution is exchange of \(j,hk\), removed by the actual inequality in the chosen parameter box.

The next question is how to escape the nearby-square support bottleneck without losing exact height reconstruction, not whether the existing residual decoder can be made faster.

## Replay

The replay verifies CRT conditions, exact original tetrahedral sums, injectivity and decoder recovery on 234 large fixtures varying all four marks. It uses only integer arithmetic.

```js
const K=49n*121n*19n*23n*47n,L=192n*K,M=24n*K,m0=1704860323n,h0=1348n;
let h=h0;
const rows=[[64,1,7,58],[3,1,1,2],[49,3,22,48],[121,1,56,100],[19,3,8,17],[23,4,0,17],[47,1,3,24]];
const mod=(a,p)=>(a%p+p)%p;
function inv(a,p){
 let r=mod(a,p),s=p,x=1n,y=0n;
 while(s){const q=r/s;[r,s]=[s,r-q*s];[x,y]=[y,x-q*y];}
 if(r!==1n)throw Error("CRT");return mod(x,p);
}
const da=(k,x,y)=>40n*h*h+25n*h+5n+k*(y*y-x*x);
const ma=(k,x,y)=>2n*(x*x+y*y)-k*(y*y-x*x)+h*h*k*k-20n*h*h-16n*h-4n;
function cls(i){
 let a=0n,p=1n;
 for(const row of rows){const q=BigInt(row[0]);a+=p*mod((BigInt(row[i])-a)*inv(p,q),q);p*=q;}
 if(p!==L)throw Error("modulus");return a;
}
for(const row of rows){
 const [p,k,x,y]=row.map(BigInt);
 if(mod(da(k,x,y)-220n,p)||mod(ma(k,x,y)-m0,p===64n?8n:p))throw Error("local CRT row");
}
const [k0,x0,y0]=[1,2,3].map(cls);
const ceilClass=(x,a)=>x+mod(a-x,L);
function root(n,p){
 let a=0n,b=1n<<BigInt(Math.ceil(n.toString(2).length/Number(p))+1);
 while(b-a>1n){const t=(a+b)/2n;if(t**p<=n)a=t;else b=t;}
 return a;
}
const T=n=>(n*n*n-n)/6n,abs=x=>x<0n?-x:x;

function decode(m,D){
 const n=root(m+D-1n,2n), F=mod(D,n);
 const q=root(625n+160n*(F-5n),2n);
 if(q*q!==625n+160n*(F-5n)||(q-25n)%80n)throw Error("quotient square");
 const h=(q-25n)/80n;
 const P=h*(D-F)/n,W=m+D-1n-n*n-20n*h*h-9n*h;
 const u=root(W+2n*P,2n),v=root(W-2n*P,2n);
 if(u*u!==W+2n*P||v*v!==W-2n*P)throw Error("guard squares");
 const j=(u+v)/2n,k=(u-v)/(2n*h),x=(n-j)/2n,y=(n+j)/2n;
 return [h,k,x,y];
}
let tests=0;const seen=new Set();
for(let j=126n;j<=151n;j++)for(let a=1n;a<=3n;a++)for(let b=1n;b<=3n;b++){
 const k=k0+L*(j+a);
 const x=ceilClass(10n**j+L*b,x0),rx=root(x,3n);
 h=ceilClass(rx/(50n*k*k)+b*L,h0);
 const dy=ceilClass(9n*rx/(10n*k),y0-x0),y=x+dy;
 const m=ma(k,x,y),D=da(k,x,y),c=h*k/2n;
 const off=[h+c-x,h+c+x,h-c-y,h-c+y,-1n-4n*h],N=5n*T(m)+m*D/2n;
 if(dy<=h*k||mod(m-m0,M)||mod(D-220n,L)||D**3n>m*m||8n*D**3n<m*m)
  throw Error("bank or box");
 if(off.reduce((s,v)=>s+v,0n)!==-1n||off.reduce((s,v)=>s+T(m+v),0n)!==N
   ||new Set(off).size!==5||off.some(v=>m+v<2n))throw Error("actual witness");
 if(decode(m,D).join()!==[h,k,x,y].join()||seen.has(N))throw Error("injectivity");
 seen.add(N);tests++;
}
console.log(tests);

```
