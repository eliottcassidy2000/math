# Pollock first escape off the nearby-square support

2026-12-11. **Proved.** For every ε>0 and all sufficiently large X there are \(\gg_\varepsilon X^{1/3-\varepsilon}\) distinct targets in \([X,2X]\) in the existing full CRT bank with five distinct positive tetrahedral summands. They can be required to satisfy
\[
 \operatorname{dist}(m+D-1,\{z^2:z\in\mathbb Z\})\gg \sqrt m .
\]
Thus these witnesses lie outside the nearby-square support of the preceding decoder. Their index radius is \(\sqrt m/2+O(m^{1/3})\), not the previously achieved sharp second-order \(\sqrt m/2+D/(4\sqrt m)+o(m^{1/6})\). Neither a prime-center theorem nor pointwise [Pollock](https://www.conjectures.io/problems/pollocksconjecture-pollock-tetrahedral) follows.

## 1. A wider box of exact witnesses

Write \(T(m)=(m^3-m)/6\), \(K=49\cdot121\cdot19\cdot23\cdot47\), \(L=192K\).
Use the [existing CRT chart and its exact witness identity](https://github.com/eliottcassidy2000/math/commit/056d507a4bfeabf1f3f6e9a4d75d70331b7b84ac). Explicitly fix \(k=7071170305\); take \((h,x,y)\equiv(1348,15274816327,2058572858)\bmod L\). Let \(n=x+y,\ j=y-x,\ a=hk/2\), and write
\[
 F(h)=40h^2+25h+5,\quad D=F(h)+knj,\quad
 W=m+D-1=n^2+j^2+(k^2+20)h^2+9h.
\]
The five offsets from \(m\) are \(h+a\pm x,\ h-a\pm y,\ -1-4h\). Their sum is \(-1\); expanding the cubics gives exactly \(N=5T(m)+mD/2\). Reduction of the formulas in the displayed CRT classes gives \(m\equiv1704860323\bmod24K,\ D\equiv220\bmod L\). For the counting proof take \(n\equiv x_0+y_0,\ j\equiv y_0-x_0\bmod 2L\). The doubled modulus ensures that dividing \(n\mp j\) by two recovers the required \(x,y\) classes.

Put \(H=(6X/5)^{1/6}\), choose \(1.06H\le n\le1.10H\), and use the windows
\[
 \frac{n^{1/3}}{2k}\le j\le\frac{3n^{1/3}}{5k},\qquad
 \frac{n^{2/3}}{20}\le h\le\frac{n^{2/3}}{18}.
\]
All congruence restrictions have fixed moduli. Uniformly \(m=n^2+O_k(H^{4/3})\), and \(D/m^{2/3}\) lies strictly between \(1/2\) and \(1\) for large \(X\) (limiting bounds \(0.6\) and \(0.6+40/324\)). Then \(N\sim5n^6/6\) is in \([X,2X]\). The two positive and two negative pair offsets have size \(\sim n/2\); their same-sign differences have magnitudes \(hk-j>0\) and \(hk+j>0\), respectively, while the singleton is \(O(H^{2/3})\). Hence the summands are positive and distinct. The furthest offset is \(h+a+x\) since \(2h>j\) and \(k>2\). As \(n-\sqrt m=O_k(m^{1/6})\), this gives radius \(\sqrt m/2+(1+k/2)h+O_k(m^{1/6})\). The two pair centers differ and are not opposite about \(m\).

## 2. Count away from the squares

Fix admissible \(n,j\) and vary real \(h\) in its window. The increasing polynomial \(W(h)\) has derivative \(\asymp_k H^{2/3}\) there, and traverses an interval of length \(\asymp_k H^{4/3}\). Its square gaps have size \(\asymp H\), so it contains \(\asymp_k H^{1/3}\) whole gaps. Take the middle third of each such gap in \(W\). Its inverse interval in \(h\) has length \(\asymp_k H^{1/3}\), and therefore contains \(\gg_k H^{1/3}/L\) allowed integers \(h\) for large \(H\). These disjoint intervals supply \(\gg_k H^{2/3}\) allowed \(h\) per \((n,j)\), all with distance from the nearest square at least a third of a gap, hence \(\gg\sqrt m\). The entire box, after this filter, has \(\gg_k H\cdot H^{1/3}\cdot H^{2/3}=\gg_k H^2\) triples. This is a statement about physical square gaps at integer heights, not a restriction imposed only modulo a modulus.

## 3. Replace the nearest-square inverse with a binary norm

For fixed \(m,D\) keep the mixed height \(Q=kW+2(D-5)\). The cross term in \(D\) completes the pair of radius squares into one square:
\[
 Q=k(n+j)^2+A h^2+B h,\qquad
 A=k(k^2+20)+80>0,\quad B=9k+50.
\]
Set \(V=4AQ+B^2\). Then
\[
 V=(2Ah+B)^2+4kA(n+j)^2.
\]
For fixed \(k\) this is the absolute norm of the imaginary quadratic integer \(z+t\sqrt{-kA}\) with \(z=2Ah+B,\ t=2(n+j)\). There are \(O_k(\tau(V))\) solutions: over each rational split prime power \(p^e\Vert V\) there are at most \(e+1\) assignments of the two prime ideal exponents, and at inert or ramified primes at most one; a principal ideal contributes at most the finite number of units. This uses ideal factorization in the maximal order, not element factorization in the displayed suborder. Each norm solution fixes \(h\) and \(n+j\). The other read gives \(nj=(D-F(h))/k\), so the ordered \((n,j)\) is fixed by \(n>j>0\). For an actual decoder, discard nonintegral or out-of-box candidates and verify the five tetrahedral values.

Since \(V\asymp_k H^2\), each \((m,D)\) has \(O_{k,\varepsilon}(H^{6\varepsilon})\) preimages. For large \(m\) the bank shells belonging to successive \(m\) are disjoint: their widths are \(O(m^{5/3})\), while the baseline spacing is \(\asymp m^2\). A target therefore determines \((m,D)\). Dividing the \(\gg H^2\) triples by the multiplicity bound proves the claim. The fixed-\(k\) box just used has only \(O(H^2)\) triples, so the exponent of this count is sharp for this box up to \(X^{o(1)}\). The proof does not require a square close to \(W\); in the retained subset it positively forbids one on the earlier scale.

## Archive transfer and the next obstruction

* [July’s anisotropic determinant gate](https://github.com/eliottcassidy2000/math/commit/3b6eb8d92d41a23cbd9703c136d32d69515411d7) prices a residual by a positive-definite norm. Here the mixed height gives a positive-definite norm fiber with a divisor bound, not a geometric extrapolation from a local solution.
* [August’s projection audit](https://github.com/eliottcassidy2000/math/commit/38ebfca05ccd78232aaf76b3d646a86bcdf5fc16) distinguishes a collision-free inverse from weaker information about the projection. Here abandoning a globally unique parameter inverse buys a larger window; the exact bound on the remaining fiber suffices.
* [November's physical tournament square](https://github.com/eliottcassidy2000/math/commit/29ef916ab4a58518154e6cc8ebac25821b74c662) keeps a joint mixed height on the same marked pair of flips. The analogous choice here is the mixed height \(kW+2(D-5)\) on the same integer tuple: its \(2knj\) term completes a square. Separate range or residue information for \(W\) and \(D\) would not bound this fiber. There is no claim that these integer tuples are tournament isomorphism classes or that every ternary norm point lifts to an actual five-term witness.

The current count is global across center/defect pairs. A conjecture-level result still needs either sufficiently dense coverage at prescribed centers in the hard bank, or a different pointwise selector. The norm decoder does not imply that a prescribed norm has a representation with the required signs, roots, height and CRT marks.

## Exact BigInt replay

Checks five distinct positive terms and their literal sum, the norm equation and inverse, and central-gap witnesses at large heights.

```js
const K=49n*121n*19n*23n*47n,L=192n*K,M=24n*K,m0=1704860323n;
const h0=1348n,k=7071170305n,x0=15274816327n,y0=2058572858n;
const A=k*(k*k+20n)+80n,B=9n*k+50n;
const mod=(a,p)=>(a%p+p)%p, above=(a,r,M=L)=>a+mod(r-a,M);
const T=n=>(n*n*n-n)/6n, abs=n=>n<0n?-n:n;
const ok=(b,m)=>{if(!b)throw Error(m)};
function root(n,p=2n){
 let a=0n,b=1n<<BigInt(Math.ceil(n.toString(2).length/Number(p))+1);
 while(b-a>1n){const t=(a+b)/2n;if(t**p<=n)a=t;else b=t;}
 return a;
}
let tested=0,passes=0;
for(let power=90n;power<=125n;power++)for(let u=1n;u<=10n;u++)for(let v=1n;v<=16n;v++){
 const n=above(10n**power+u*L,x0+y0,2n*L),r=root(n,3n);
 const j=above((50n+u)*r/(100n*k),y0-x0,2n*L);
 const h=above(r*r/20n+v*(n/r)/3000n,h0);
 const x=(n-j)/2n,y=(n+j)/2n,a=h*k/2n;
 const F=40n*h*h+25n*h+5n,D=F+k*n*j,W=n*n+j*j+(k*k+20n)*h*h+9n*h,m=W-D+1n;
 const N=5n*T(m)+m*D/2n;
 ok(mod(x-x0,L)===0n&&mod(y-y0,L)===0n,'radius classes');
 ok(mod(m-m0,M)===0n&&mod(D-220n,L)===0n,'CRT');
 ok(8n*D**3n>m*m&&D**3n<m*m&&mod(D,2n)===0n,'defect window');
 const o=[h+a-x,h+a+x,h-a-y,h-a+y,-1n-4n*h];
 ok(new Set(o).size===5&&o.every(z=>m+z>=2n),'positive distinct');
 ok(o.reduce((s,z)=>s+z,0n)===-1n&&o.reduce((s,z)=>s+T(m+z),0n)===N,'witness');
 const Q=k*W+2n*(D-5n), z=2n*A*h+B, y0p=n+j;
 ok(z*z+4n*k*A*y0p*y0p===4n*A*Q+B*B,'norm');
 const hh=(z-B)/(2n*A), P=(D-(40n*hh*hh+25n*hh+5n))/k;
 const gap=root(y0p*y0p-4n*P);
 ok(hh===h&&gap===n-j&&(y0p+gap)/2n===n&&(y0p-gap)/2n===j,'inverse');
 const b=root(W), near=W-b*b, far=(b+1n)**2n-W;
 if(3n*near>=2n*b+1n&&3n*far>=2n*b+1n){passes++;ok(near>root(m,3n)&&far>root(m,3n),'outside old support');}
 const radius=o.reduce((s,z)=>s>abs(z)?s:abs(z),0n);
 ok(radius===h+a+x&&abs(2n*radius-root(m))<(2n*k+20n)*root(m,3n),'radius');
 tested++;
}
ok(passes>0,'must have witnesses in central part of gaps');
console.log({tested,passes});
```
