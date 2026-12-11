# The zero-norm Pollock center exponent is sharp

Fix the signed mismatch \(v=\pm s/4\) with \(s\) a positive integer, a defect window \(c m^{2/3}\le D\le C m^{2/3}\) with \(0<c<C\), and the sharp-radius scale
\[
 \frac{\sqrt m}{2}+\frac{\sqrt{s}\,m^{1/4}}4+\frac{3D}{8\sqrt m}
       +K m^{1/12}
\]
from [Cauchy's tangent-factor proof](https://github.com/eliottcassidy2000/math/blob/947cb87a9d0f899dfc3827a0d4447f96ab2bfbce/05-knowledge/results/cauchy_pollock_fixed_center_tangent_factor_sparsity_20261211.md). For either sign and \(K\) sufficiently large in terms of the fixed data, the number of centers \(m\in[M,2M]\) admitting a **zero-norm** witness is \(M^{5/12+o(1)}\). The upper bound \(O(M^{5/12}\log M)\) is [Heraclitus's tangent window estimate](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/heraclitus_pollock_zero_norm_exceptional_centers_tangent_window_20261211.md). The lower bound here is constructive and uses five distinct positive indices. A short-divisor argument also removes the \(m^\epsilon\) loss from Cauchy's nonzero-norm count. Neither result gives pointwise coverage or resolves Pollock.

## Integral parametric zero factor

Use Cauchy's notation \(\lambda\in\{1,-1\}\), \(v=-\lambda s/4\), \(g=\lambda h\), \(G=4g\). Choose integers \(G\equiv s\bmod4\) and \(t\equiv0\bmod4\), with \(G\) large and \(t\) in the range specified below. Set
\[
 P=2(G+2\lambda)+(G-s)t,\qquad
 m=G\big[(G+2\lambda)t+(G-s)t^2/4\big].
\]
Then \(P\equiv2G\bmod4\), \(m\) is a positive multiple of four for our parameters, and
\[
 4m(G-s)=G\big[P^2-4(G+2\lambda)^2\big].
\]
Take \(z=1,\ a=1,\ b=G/2+1,\ n=(P+G)/2+2\), \(h=\lambda G/4\), and assign \((A,B)=(a,b)\) for \(\lambda=1\) and \((b,a)\) otherwise. The offsets are \(h+n/2\pm A,\ h-n/2\pm B,\ -1-4h\), with sum \(-1\). Both doubled pairs consist of integers because \(P\equiv2G\bmod4\), and \(h+v=\lambda(G-s)/4\) is integral. With
\[
 W=n^2+2(a^2+b^2)+20h^2+9h+v,\qquad D=W-m+1,
\]
\(W\) is integral because it equals the sum of squared offsets plus \(h+v-1\). Now \(P=2(n-2b+2g)\); the displayed identity is exactly \(F_m(g,n-2b)=0\). Also \(a^2=z^2\), so reversing the tangent-factor identity gives Cauchy's exact cubic moment equation. Expanding the tetrahedral polynomial \(T(x)=(x^3-x)/6\) gives the claimed target \(5T(m)+mD/2\). The replay checks this target directly, without using the elimination. The within-pair differences are nonzero, the two pair means separate on scale \(\sqrt m\), and the singleton stays on scale \(m^{1/4}\); these are five different positive indices for large \(G\).

## Sharp radius and number of centers

Write \(t=2G/s-uG^{2/3}\), where \(u\) varies over a fixed compact interval of positive numbers. Uniformly on such intervals,
\[
 m=\frac{G^4}{s^2}(1-suG^{-1/3}+O(G^{-2/3})),\qquad
 \delta=G-\sqrt{s}\,m^{1/4}=\frac{su}{4}G^{2/3}+O(G^{1/3}).
\]
Put \(H=\sqrt m\). The zero identity gives \((P/2)^2=m(1-s/G)+(G+2\lambda)^2\), whence
\[
 n-H=\frac G2-\frac{sH}{2G}+O(1)=\delta+O(G^{1/3}).
\]
Here the first expansion has bounded error because \(H/G^2\) and \(G^2/H\) stay bounded; the second uses \(\delta^2/G=O(G^{1/3})\). Since \(D=n^2-m+O(G^2)\), this yields \(D/(2H)=\delta+O(G^{1/3})\). In particular \(D/m^{2/3}\to (s^{4/3}/2)u\) uniformly. The radius is \(n/2+G/4+1\), so subtracting the three leading terms of the stated radius leaves \(O(G^{1/3})=O(m^{1/12})\). Choose the interval of \(u\)'s so that its limiting defect ratios lie strictly inside \((c,C)\).

In a fixed inner subinterval of \(G^4/s^2\in[M,2M]\), there are \(\asymp M^{1/4}\) choices of \(G\) on the required lattice. Each has \(\asymp G^{2/3}=\asymp M^{1/6}\) choices of \(t\), and each generated \(m\) remains in \([M,2M]\) for large \(M\). For any one \(m\) the zero-factor equation forces \(G\mid4sm\). Once \(G\) is given, the defining quadratic is strictly increasing in positive \(t\) for large \(G\), so there is at most one \(t\). The standard divisor bound limits multiplicity to \(O_{s,\epsilon}(M^\epsilon)\). Thus there are \(\gg M^{5/12-\epsilon}\) distinct centers for both signs, for every \(\epsilon>0\). This also includes the degenerate case \(s+2\lambda=0\).

## Nonzero norm: at most one pivot divisor per tangent address

For fixed \(g,q=n-2b\), the positive integer pivot \(n+2g=q+6g+2z\) lies in a window of length \(O(m^{1/12})\) and is of size \(\asymp\sqrt m\). By Cauchy's exact factor it divides \(4F_m(g,q)\), whose absolute value is \(O(m^{2/3})\). If two different pivot divisors existed, their gcd would be at most their difference and their least common multiple would be \(\gg m^{11/12}\). This cannot divide a nonzero \(4F_m\). The single candidate pivot determines \(n,b,z\), then \(a\ge0\) and \(D\) uniquely. Cauchy's tangent lattice count therefore gives \(O(1+W_0/m^{7/12})\) nonzero-norm sorted witnesses in a defect interval of length \(W_0\), with no divisor loss.

## Replay

The replay checks 2,016 exact witnesses, both signs and the first sixteen mismatch sizes. Among other things it evaluates the five tetrahedral summands as integers, checks distinctness and the zero tangent factor, and verifies a fixed sharp-radius bound in every case.

```js
console.log((()=>{
const T=x=>(x**3n-x)/6n,abs=x=>x<0n?-x:x;
function root(n,k){let a=0n,b=1n<<BigInt(Math.ceil(n.toString(2).length/Number(k))+1);
 while(b-a>1n){const x=(a+b)/2n;if(x**k<=n)a=x;else b=x;}return a;}
function ok(x,t){if(!x)throw Error(t);}
let checked=0;
for(let s of Array.from({length:16},(_,i)=>BigInt(i+1)))for(let j=15n;j<=31n;j+=2n)for(let d=1n;d<=7n;d++){
 const G=4n*s*(10n**j+d)+s,u=root(G*G,3n);
 const t=4n*((2n*G/s-(10n+d)*u/20n)/4n);
 for(let lam of [-1n,1n]){
  const P=2n*(G+2n*lam)+(G-s)*t;
  const m=G*((G+2n*lam)*t+(G-s)*t*t/4n);
  const a2=2n,b2=G+2n,h4=lam*G,n2=P+G+4n,v4=-lam*s;
  const A2=lam===1n?a2:b2,B2=lam===1n?b2:a2;
  const V4=[h4+n2+2n*A2,h4+n2-2n*A2,h4-n2+2n*B2,h4-n2-2n*B2,-4n-4n*h4];
  ok(V4.every(x=>x%4n===0n)&&(h4+v4)%4n===0n,"integral");
  const V=V4.map(x=>x/4n),ss=V.reduce((a,x)=>a+x*x,0n),D=ss+(h4+v4)/4n-m;
  ok(m%2n===0n&&D>0n&&new Set(V).size===5,"physical indices");
  ok(V.every(x=>m+x>=2n)&&V.reduce((s,x)=>s+x,0n)===-1n,"sum minus one");
  ok(V.reduce((s,x)=>s+T(m+x),0n)===5n*T(m)+m*D/2n,"exact target");
  ok(4n*(m+D-ss)===h4+v4,"mismatch offset");
  const q2=n2-2n*b2;
  ok(m*(G-s)*4n===G*(P*P-4n*(G+2n*lam)**2n),"zero divisor");
  ok(P===q2+G,"tangent");
  const H=root(m,2n),F=root(s*s*m,4n),U=root(m,12n);
  const R=V.reduce((u,x)=>abs(x)>u?abs(x):u,0n);
  ok(4n*R===n2+G+4n,"radius extremality");
  ok(abs(8n*(R-H/2n-F/4n)*H-3n*D)<=1000n*U*H,"sharp upper radius");
  ok(1000n*D**3n>m*m&&D**3n<10000000000000n*m*m,"defect window");
  checked++;
 }
}
return checked;
})());
```
