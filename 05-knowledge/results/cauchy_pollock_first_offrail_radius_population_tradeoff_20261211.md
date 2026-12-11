# Widening the first off-rail Pollock family without losing its sharp radius

2026-12-11. **Proved.** In every sufficiently large \([X,2X]\), the original full CRT bank contains \(\gg X^{1/6}\) distinct exact targets with five distinct positive summands, offset sum \(-1\), and mismatch \(v=-1/4\), at the full sharp radius scale
\[
 R=\sqrt m/2+m^{1/4}/4+3D/(8\sqrt m)+O(m^{1/12}).
\]
This improves the \(X^{5/36}\) family in [the first sharp off-rail result](https://github.com/eliottcassidy2000/math/commit/3e622f5dd7660b32dc87d7da56498bb827ba1468). More generally for every \(1/12\le\theta<1/4\) the same center/defect bank has \(\gg_{\theta,\epsilon}X^{5/36+\theta/3-\epsilon}\) such targets at error \(O(m^\theta)\) from the two sharp correction terms. The \(\epsilon\) loss is absent for \(\theta\le1/8\). This still counts targets across centers, not witnesses at prescribed \(m\), and does not resolve [Pollock](https://conjectures.io/problems/pollocksconjecture-pollock-tetrahedral).

## 1. A free third parameter on the same mismatch rail

Keep \(h=a+1/4,\ b=2a+1/2,\ v=-1/4\). Use the old parameters \(a,k\) and add a nonnegative integer \(l\) by
\[
 j=2a+3/2+l,\quad n=16a^2+16a+9/2-2ak+(8a+1)l.
\]
If \(D_0=40a^2+42a+12+k(8a^2+8a+3)-ak^2\), put
\[
 D=D_0+4a(k+1)l+2l^2,\qquad
 W-n^2=28a^2+27a+23/4+(4a+3)l+l^2,\quad m=W-D+1.
\]
One exact way to derive the extension is to set \(n=4bj+e\) with \(e=3-j+2a-2ak\). Then substituting in the mismatch equations of the previous paper gives the displayed \(D,W\) as polynomial identities. Equivalently, the offsets
\[
 2h\pm(n-j)/2,\qquad \pm(n+j)/2,\qquad -1-4h
\]
give \(m+D-A_2=a\) and \(B_3+1=3ma\), where \(A_2,B_3\) are their quadratic and cubic moments. Thus \(v=a-h=-1/4\) and these are actual tetrahedral witnesses. Their integrality follows because the first radius and center are both half-integral while the second pair is integral. The originals are all distinct and positive for large \(a\) and \(l=o(a)\). Re-pairing can't give \(v=0\) for this witness, since the other four slots are large and none can supply the singleton with \(h=a\).

Use \(K=49\cdot121\cdot19\cdot23\cdot47,\ L=192K\) and the previous \((a,k)\equiv(5445397252,19614774648)\bmod L\) with \(l\equiv0\bmod L\). The new terms preserve \(m\equiv1704860323\bmod24K,\ D\equiv220\bmod L\). Choose \(3.2a^{2/3}\le k\le3.8a^{2/3}\) and \(0\le l\le c a^{4\theta}\) with a small fixed \(c>0\). Then \(n\sim16a^2,\ m\sim n^2\) and \(D/m^{2/3}\) stays in a compact subinterval of \((1/2,1)\). As before, a fixed relative-width band of \(a\asymp X^{1/12}\) puts the literal targets in \([X,2X]\). The number of permitted triples is \(\gg_\theta X^{5/36+\theta/3}\).

## 2. The actual radius

For \(l\ge0\) the largest absolute offset is \(R=(n+j)/2=n/2+a+3/4+l/2\). Write \(H=\sqrt m\). Since \(W-n^2=O(a^2)\), the center equation gives \(n-H=D/(2H)+O(1)\). The two expansions
\[
 \frac{m^{1/4}}4=a-\frac{k}{16}+\frac l4+O\bigl(1+(k+l)^2/a\bigr),
 \qquad
 D/H=k/2+O\bigl(1+(k+l)^2/a\bigr)
\]
follow directly from \(n\) and \(D\). Combining them gives
\[
 R-\sqrt m/2-m^{1/4}/4-3D/(8H)
   =l/4+O\bigl(1+(k+l)^2/a\bigr)=O(m^\theta),
\]
using \(\theta\ge1/12\), \(k=O(a^{2/3})\), and \(l=o(a)\). At the bottom scale \(l=O(a^{1/3})\) this retains the sharp second term with the same error exponent.

## 3. General fibers are binary norms; narrow fibers are injective

For a given \(N\) the bank shells determine \(m,D\). Put \(Q=W-n^2\). Since \(Q\sim28a^2\) and \(n\sim16a^2\), we still have \(n=\lfloor\sqrt W\rfloor-1/2\). The exact mixed read is
\[
 Q=j^2+24a^2+21a+7/2,\qquad
 3(32Q+35)=\bigl(3(16a+7)\bigr)^2+6(4j)^2.
\]
This norm in \(\mathbb Q(\sqrt{-6})\) has \(O_\epsilon(a^\epsilon)\) representations after renaming \(\epsilon\): split prime ideal exponents have at most \(\tau\) choices and the unit group is finite. Each solution gives \(a,j\), then \(l,k\) uniquely from \(j,n\). This proves the all-window bound.

For \(\theta\le1/8\), use the same exact \(Q\) but no divisor loss. If two parameter choices share \(Q\), let \(\Delta=a'-a,\ J=j'-j\). Since the leading part \(28a^2\) is monotone and the perturbation is \(O(a(l+1))\), we have \(|\Delta|+|J|=O(l+l'+1)\). More precisely the comparison \(Q'=Q\) first shows \(a'\asymp a\), and then subtracting their leading terms shows \(|a'-a|\ll l+l'+1\); the bound for \(J\) follows from the definition of \(j\). Direct subtraction gives
\[
 4a(12\Delta+J)+21\Delta+24\Delta^2+(3+2l)J+J^2=0.
\]
The integer \(12\Delta+J\) has absolute value \(O((l+l'+1)^2/a)\). It must be zero for large \(a\) if \(\theta<1/8\), or at \(\theta=1/8\) by taking \(c\) a sufficiently small fixed constant. Substitute \(J=-12\Delta\): either \(\Delta=0\), or \(168\Delta=15+24l\). The latter is impossible modulo 24. Thus \(\Delta=J=0\), and \(a,l,k\) all coincide. This is why the count at the sharp radius is genuinely \(\gg X^{1/6}\), not a divisor-loss statement.

### Archive transfers

* [July radius-parametric window stack](https://github.com/eliottcassidy2000/math/commit/f5adb90fb007e2d40d562d770743393fabc24c88) suggests carrying the radius allowance as a parameter rather than conflating the exact edge with a weaker broad band. Here \(l\) stays visible all the way to its radius cost.
* [August primitive affine determinant shells](https://github.com/eliottcassidy2000/math/commit/b46105545a45e088e333166dabdfc2ff1f538de5) distinguishes congruence toggles from physical carrier preservation. Here \(l\equiv0\bmod L\) keeps the CRT bank, but actual cubic expansion verifies that moving \(l\) stays on the same nonzero-mismatch rail.
* [October legal-path reconstruction audit](https://github.com/eliottcassidy2000/math/commit/9f2a9722ef3a01c5db9b97757bce488b99caa2c5) suggested keeping the joint marks until they can separate actual candidates. In the marked five-slot read, the square decoder finds the sum of radii \(n\); the binary norm retains the relative radius \(j\) and singleton mark \(a\), which the tournament class alone cannot recover.

The next advance would either vary both relative-center marks while preserving the joint integer congruence, or arrange coverage at a *prescribed* \(m\). Neither follows from widening this one exact strip.

## Replay

Verifies both strip endpoints through \(\theta=1/8\), including norm identity, cubic quotient, CRT bank, exact distinct summands, the square decoder, and the sharp-radius residual in the narrower strip.

```js
const ok=(v,m)=>{if(!v)throw Error(m)};
const K=49n*121n*19n*23n*47n,L=192n*K,M=24n*K;
const rows=[[64n,4n,56n],[3n,1n,0n],[49n,8n,21n],[121n,9n,73n],[19n,7n,8n],[23n,6n,1n],[47n,0n,38n]];
const mod=(x,p)=>(x%p+p)%p;
function output(a,k,l=0n){
 const n2=32n*a*a+32n*a+9n-4n*a*k+2n*(8n*a+1n)*l, D=40n*a*a+42n*a+12n+k*(8n*a*a+8n*a+3n)-a*k*k+4n*a*(k+1n)*l+2n*l*l;
 const w4=n2*n2+112n*a*a+108n*a+23n+4n*((4n*a+3n)*l+l*l);
 ok(w4%4n===0n,'W integrality');const W=w4/4n,m=W-D+1n;
 return {n2,D,W,m};
}
for(const [p,a,k] of rows){
 const {D,m}=output(a,k);ok(!mod(D-220n,p)&&!mod(m-1704860323n,p===64n?8n:p),'CRT row');
}
function crt(i){
 let x=0n,B=1n;
 for(const row of rows){const p=row[0];while(mod(x-row[i],p))x+=B;B*=p;}
 ok(B===L,'modulus');return x;
}
const [a0,k0]=[crt(1),crt(2)],lift=(v,r)=>v+mod(r-v,L);
function root(n,k){
 let a=0n,b=1n<<BigInt(Math.ceil(n.toString(2).length/Number(k))+1);
 while(b-a>1n){const x=(a+b)/2n;if(x**k<=n)a=x;else b=x;}
 return a;
}
const T=x=>(x*x*x-x)/6n;
let checked=0,second=0;const seen=new Set();
for(let pow=65n;pow<=104n;pow++)for(let i=1n;i<=7n;i++)for(let z=0n;z<5n;z++)for(const q of [3n,2n]){
 const a=lift(10n**pow+i*L,a0), s=root(a*a,3n), k=lift((32n+z)*s/10n,k0);
 const l=lift(root(a,q)/100n+z*L,0n);
 const {n2,D,W,m}=output(a,k,l),h4=4n*a+1n,j2=4n*a+3n+2n*l;
 const Q4=4n*W-n2*n2;
 ok(3n*(8n*Q4+35n)===(3n*(16n*a+7n))**2n+24n*j2*j2,'binary norm');
 const o=[2n*h4+n2-j2,2n*h4-n2+j2,n2+j2,-n2-j2,-4n-4n*h4];
 ok(o.every(x=>x%4n===0n),'integer offsets');const r=o.map(x=>x/4n);
 ok(new Set(r).size===5&&r.every(x=>m+x>=2n),'positive distinct');
 ok(D>0n&&8n*D**3n>m*m&&D**3n<m*m&&!mod(m-1704860323n,M)&&!mod(D-220n,L),'bank shell');
 const B3=r.reduce((s,x)=>s+x*x*x,0n),A2=r.reduce((s,x)=>s+x*x,0n);
 ok(B3+1n===3n*m*a&&m+D-A2===a&&r.reduce((s,x)=>s+x,0n)===-1n,'cubic quotient');
 const N=5n*T(m)+m*D/2n;
 ok(r.reduce((s,x)=>s+T(m+x),0n)===N,'actual witness');
 ok(r.every((x,i)=>i===4||(-1n-x)!==4n*a)&&(-1n-r[4])===h4,'no zero mismatch by re-pairing');
 ok(2n*root(W,2n)-1n===n2,'half-integral square decoder');
 const R=(n2+j2)/4n;
 ok(r.every(v=>-R<=v&&v<=R)&&R===r[2],'radius');
 const H=root(m,2n),F=root(m,4n);
 ok(500n*(2n*R-H)<251n*F,'asymptotic cap 0.251 on large controls');
 if(q===3n){const q12=root(m,12n);const residual=(8n*(2n*R-H-F/2n))*H-6n*D;
  ok(-100n*q12*H<=residual&&residual<=100n*q12*H,'next-radius residual');second++}
 ok(!seen.has(N),'distinct targets');seen.add(N);checked++;
}
console.log({checked,second,a0:String(a0),k0:String(k0)});
```
