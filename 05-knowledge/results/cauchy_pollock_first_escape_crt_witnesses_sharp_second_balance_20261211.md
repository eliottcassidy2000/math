# Exact first-escape Pollock witnesses in the full CRT bank

This gives a positive construction in the project’s prescribed odd bank, not just in its dyadic relaxation. For every sufficiently large dyadic interval \([X,2X]\), there are
\[
 \gg X^{2/9}/\log X
\]
distinct targets \(N=5T(m)+mD/2\) with the full bank conditions
\[
 T(x)=(x^3-x)/6,\quad
 K=49\cdot121\cdot19\cdot23\cdot47,\quad L=192K,
\quad m\equiv1704860323\bmod24K,\quad D\equiv220\bmod L,\quad
 \tfrac12 m^{2/3}\le D\le m^{2/3}.
\]
Each has an exact representation by five distinct positive tetrahedra. Their arguments have total index deficit **one**, with two different non-mirror pair centers, and the actual index radius is
\[
 R=\frac{\sqrt m}{2}+\frac{D}{4\sqrt m}+o(m^{1/6}).
\]
The \(D/(4\sqrt m)\) term is optimal to first order on the \(q=1\) lane. This supplies actual integers after the [negative anchored and zero-quotient results](cauchy_pollock_first_escape_independent_centers_no_zero_norm_20261211.md). **No primality claim on \(m\)**, no absolute-height selector for arbitrary \(N\), and no resolution of Pollock.

## Read the exact height backward

Choose a positive even \(h\), a positive integer \(k\), and \(a=hk/2\). Use offsets
\[
 h+a-x,\ h+a+x,\ h-a-y,\ h-a+y,\ -1-4h.
\]
Their sum is \(-1\). With \(\Delta=y^2-x^2\), prescribe
\[
 \begin{split}
 m&=2(x^2+y^2)-k\Delta+h^2k^2-20h^2-16h-4,\\
 D&=40h^2+25h+5+k\Delta.
 \end{split} \tag{1}
\]
The sum of cubes of the five offsets is \(3hm-1\), and their square sum satisfies \(D=A_2-m+h\). Substituting into the original tetrahedral identity gives exactly the desired sum. Thus prescribing the quotient \(h\) first resolves the height equation; \(m,D\) are computed integers, not free residues combined with a real witness.

Here is a complete CRT certificate with **fixed quotient \(h=1348\)**. At each modulus prescribe \((k,x,y)\) as follows:
\[
\begin{array}{r|rrr}
p^j&k&x&y\\\hline
64&1&7&58\\
3&1&1&2\\
49&3&22&48\\
121&1&56&100\\
19&3&8&17\\
23&4&0&17\\
47&1&3&24
\end{array}
\]
Substitution in (1) gives the required \(D\) at every listed modulus and the required \(m\) at each odd modulus and mod 8 in the first row. The latter suffices since \(24K\) contains exactly \(2^3\). Equivalently, modulo \(L\), choose
\[
 (k,x,y)\equiv(7071170305,\ 15274816327,\ 2058572858).
\]
Notice that \(h\equiv4\bmod8\), on the permitted nonzero quotient rail. If \((s,t)\) are the doubled pair-center shifts and \(K_{\rm norm}\) the norm in the earlier pair reduction, then \(s+t=4h\ne0\) and neither shift vanishes for large \(k\). The exact argument above verifies all original conditions. Also the norm is nonzero in the constructed large-\(k\) regime: from \(s=h(2+k), t=h(2-k)\) and doubled radii \(2x,2y\), its value has leading term \(16h x^2\), since \(k\Delta=O(x^{4/3})=o(x^2)\).

## Scale and injectivity

Fix \(k\) in its class with \(k\asymp\log X\), keeping it constant while producing targets in this dyadic interval. Take positive \(x\asymp X^{1/6}\) in its class. Set \(y=x+j\) with \(j\equiv2058572858-15274816327\bmod L\), and choose \(j\) in
\[
 \left[\frac{3}{5}\frac{4^{2/3}}{2k}x^{1/3},
       \frac{4}{5}\frac{4^{2/3}}{2k}x^{1/3}\right].
\]
Then uniformly \(m=(4+o(1))x^2\), and \(D/m^{2/3}\) lies between \(3/5+o(1)\) and \(4/5+o(1)\). The arguments are positive. Within a pair they are distinct; across pairs the potentially close endpoints differ by \(j\pm hk\), and \(j\gg k\), so both are nonzero. The singleton near its fixed offset is separated from all four growing radii.

Choose a fixed proportion subinterval of \(x\asymp X^{1/6}\) whose leading targets \( (160/3)x^6\) lie strictly within \([X,2X]\). There are \(\gg X^{1/6}\) allowed \(x\) and, for each, \(\gg X^{1/18}/\log X\) allowed \(j\). For fixed \(h,k\), the value of \(D\) recovers \(\Delta\); \(m\) then recovers \(x^2+y^2\). The positive \(x,y\) are unique. Different \(m\)'s have disjoint target shells for sufficiently large \(m\), since each shell has width \(O(m^{5/3})\) and the spacing of \(5T(m)\) is of order \(m^2\). This proves the count.

## The second balance term

In the above box \(R=y+a-h\). Equation (1) gives
\[
 4y^2-m=(k+2)\Delta-h^2k^2+20h^2+16h+4
       =D(1+2/k)+O(k^2+1).
\]
Since \(y\sim\sqrt m/2\), dividing the difference of squares yields
\[
 R=\frac{\sqrt m}{2}+\frac{D}{4\sqrt m}+o(m^{1/6}).
\]
The addition \(a-h=O(\log X)\) is below the second term. One can instead fix \(k\) at an arbitrarily large value in the same class: this gives \(\gg_k X^{2/9}\) targets, with second-term coefficient \((1+2/k)/4\).

Conversely any actual \(q=1\) witness, even without the pair restriction, that has \(R=O(\sqrt m)\) satisfies \(|h|=O(\sqrt m)\) by the formula for the cube sum. On the box slice with total offset \(-1\), the extremal argument from the first-escape obstruction gives \(A_2\le4R^2+1\). Hence \(4R^2\ge m+D-O(\sqrt m)\), which proves the lower bound \(R\ge\sqrt m/2+D/(4\sqrt m)-O(1)\) in this bank. Larger radii already satisfy the bound. This is a matching asymptotic on the \(q=1\) lane, not a bound on all possible representations of a fixed target.

## Marks and archive transfers

Riemann’s recent Syracuse reverse-carry search suggests fixing the short quotient before exposing the forward choices; here the reverse step is the exact identity (1), not a transfer of Syracuse dynamics. Hadamard’s entropy/height contact and the subsequent guard discussions likewise distinguish a shared leading scale from a genuinely different next term. Euler’s progression reflections suggest leaving pair centers as marks; composing the arithmetic reflections about \(m+h+a\) and \(m+h-a\) is a translation by \(4a\) up to sign, invisible if the marked pair centers are forgotten.

- [July S57 doubly balanced resonance](https://github.com/eliottcassidy2000/math/commit/1af620e90a1c0d088f8f9ca0b5f2366369421bd6): cancel the common leading term before trying to tune the slower variable. The equal radius slopes give the leading height and their small difference adjusts the exact defect.
- [October composable tournament port constraints](https://github.com/eliottcassidy2000/math/commit/4eb3c4555da77ec3ebd4d1c4cd3250e13dda9b1d): retain exact compatibility data when combining separate residue pieces. Here the CRT table is in the actual polynomial parameters, not in a projection of the equations.
- [July S64 failed slow–fast interpolation](https://github.com/eliottcassidy2000/math/commit/630da2e9e4d4a57d0f42867ac84bc83966f51673): a correct leading window need not control an integer witness. Here distinctness, defect window, and second balance coefficient are proved separately from the exact identity.

The next problem is whether a union of materially different quotient rails can control the exceptional values of \(N\), or whether a different selector can hit individual prescribed heights. This construction supplies sparse exact witnesses in every large dyadic shell, not every height.

## Replay

The script directly verifies the full CRT, the exact five cubics, distinct positivity, the defect window and the radial placement on 108 large integer fixtures. It has no primality assumption or floating-point evaluation of the sums.

```js
const K=49n*121n*19n*23n*47n,L=192n*K,M=24n*K,m0=1704860323n,h=1348n;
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
let tests=0;
for(let j=80n;j<116n;j++){
 const k=k0+L*j;
 for(let i=0n;i<3n;i++){
  const x=ceilClass(10n**j+L*i,x0);
  const dy=ceilClass(9n*root(x,3n)/(10n*k),y0-x0),y=x+dy;
  const m=ma(k,x,y),D=da(k,x,y),a=h*k/2n;
  const off=[h+a-x,h+a+x,h-a-y,h-a+y,-1n-4n*h];
  const A=off.reduce((s,v)=>s+v*v,0n), C=off.reduce((s,v)=>s+v**3n,0n);
  if(off.reduce((s,v)=>s+v,0n)!==-1n || C+1n!==3n*h*m || D!==A-m+h)throw Error("moment lift");
  if(mod(m-m0,M)||mod(D-220n,L)||D<=0n||D**3n>m*m||8n*D**3n<m*m)throw Error("actual bank");
  const ns=off.map(v=>m+v);
  if(new Set(ns).size!==5||ns.some(v=>v<2n)||ns.reduce((s,v)=>s+T(v),0n)!==5n*T(m)+m*D/2n)throw Error("five exact values");
  const R=off.reduce((s,v)=>abs(v)>s?abs(v):s,0n);
  if(R!==y+a-h||2n*R<=root(m,2n))throw Error("near-boundary placement");
  tests++;
 }
}
console.log(JSON.stringify({tests,h:String(h),k0:String(k0),x0:String(x0),y0:String(y0)}));
```
