# Signed cancellation expands the Pollock off-square family to exponent 7/18

2026-12-11. **Proved.** In the same full CRT bank, for each \(1/3<\gamma\le1/2\) and each \(\varepsilon>0\), every sufficiently large \([X,2X]\) contains
\[
 \gg_{\gamma,\varepsilon}X^{\,2/9+\gamma/3-\varepsilon}
\]
distinct exact five-tetrahedron targets with distinct positive summands, index radius \(\sqrt m/2+O(m^\gamma)\), and \(m+D-1\) in the middle third of an actual square gap. At \(\gamma=1/2\), the radius can be bounded by \((1/2+\eta)\sqrt m\) for any fixed \(\eta>0\), with the implicit constant in the count then depending on \(\eta\). This counts across nominal centers and does not prove Pollock pointwise or assert prime centers. The sharper, smaller-radius first escape remains a separate result.

## The negative signed rail

Use \(T(m)=(m^3-m)/6\) and the exact identities and CRT classes in the [positive-rail off-square construction](https://github.com/eliottcassidy2000/math/commit/09c5946c9879b85db0455b338a4c23b6f457e717). In particular fix \(k=7071170305\), set \(E=k^2+20\), and keep the stated classes for \(n,j\) modulo \(2L\) and \(h\) modulo \(L\). The equations are
\[
 D=40h^2+25h+5+knj,\quad W=m+D-1=n^2+j^2+Eh^2+9h.
\]
Put \(H=(6X/5)^{1/6}\), and choose \(n\) in \([1.06H,1.10H]\). Fix a sufficiently small \(c>0\), independent of \(X\), and now choose the *negative* radius difference in
\[
  -80c^2 n^{4\gamma-1}/k\ \le j\le\ -60c^2 n^{4\gamma-1}/k.
\]
At each retained \(n,j\), choose \(h\) so that \(.60n^{4/3}\le D\le .70n^{4/3}\). There is a whole real interval of such \(h\) inside \([cn^{2\gamma},2cn^{2\gamma}]\): the endpoint values of \(40h^2+knj\) bracket it by terms of order \(n^{4\gamma}\gg n^{4/3}\). The positive linear term is lower order. The derivative of \(D\) is \(\asymp c n^{2\gamma}\) on this interval, so its length is \(\asymp_c n^{4/3-2\gamma}\). Thus \(knj\) cancels a larger quadratic contribution without widening the allowed \(D\) window.

We have \(m\ge n^2-.70n^{4/3}\) and \(m\le (1+O_k(c^2))n^2+O_c(n)\). For \(\gamma<1/2\) the upper bound sharpens to \(m\sim n^2\). At the endpoint shrink \(c\) so the displayed \(n\) band still maps strictly inside \([X,2X]\) by \(N=5T(m)+mD/2\), and so \(1/2<D/m^{2/3}<1\). The offsets \(h+hk/2\pm(n-j)/2,\ h-hk/2\pm(n+j)/2,\ -1-4h\) realize \(N\) exactly as before. They are distinct: the respective differences between the two positive and two negative pair endpoints are \(hk-j\) and \(hk+j\), both positive when \(c\) is small. The singleton stays much closer to zero than these four endpoints. All indices are positive. Their maximum absolute offset \(R=h+hk/2+(n-j)/2\) satisfies \(R=\sqrt m/2+O_k(m^\gamma)\); at the endpoint \(R\le n/2+O_k(cn)\) and \(m\ge(1-o(1))n^2\), so shrinking \(c\) gives the asserted \(\eta\) bound.

## Full square gaps survive the narrow defect band

The allowed real \(h\) interval maps under \(W\) to a band of width \(\asymp n^{4/3}\), since the derivative \(2Eh+9\) is comparable to \(80h+25\). It contains \(\asymp n^{1/3}\) full square gaps. Each middle-third interval pulls back to an \(h\) interval of length \(\gg_k c^{-1}n^{1-2\gamma}\). For \(\gamma<1/2\), those lengths grow. At the endpoint, they are bounded below by a fixed number exceeding \(2L\) if \(c\) was chosen small enough: the middle-third width is at least \(n/2\) for large \(n\), and the upper derivative is at most \(5Ec n\). In both cases, the number of \(h\) in the fixed residue class in all these disjoint intervals is \(\gg_{k,c} n^{4/3-2\gamma}\). This establishes genuine integer height selection at the \(h\) stage, not only local congruences.

## Count the signed fibers

The same mixed height still works without a sign assumption on \(j\). With \(A=kE+80,\ B=9k+50,\ Q=kW+2(D-5)\), the norm
\[
 4AQ+B^2=(2Ah+B)^2+4kA(n+j)^2
\]
bounds the preimage of a fixed \((m,D)\) by \(X^{o(1)}\) exactly as in the positive-rail note. Here the roots from sum \(n+j\) and product \(nj\) have opposite signs, so they recover \(n,j\) unambiguously. The distinct targets have unique bank coordinates for large \(m\). Counting triples before dividing by the norm multiplicity gives
\[
 H\cdot H^{4\gamma-1}\cdot H^{4/3-2\gamma}=H^{4/3+2\gamma}.
\]
This is the asserted exponent. The negative rail introduces more room to choose the marks but still offers no proof of a norm preimage at *each* prescribed \((m,D)\).

### Three independently drawn archive sources

* [June dominance-dodge and short-interval criterion](https://github.com/eliottcassidy2000/math/commit/1535f6ebe5240452cff20e769822c225aee827f0) motivates counting whole short components instead of extrapolating their existence from total interval length. Above this is exactly the middle-third inverse interval exceeding the step of the CRT class at the endpoint.
* [November physical signed tournament patch](https://github.com/eliottcassidy2000/math/commit/66994cd2e349be75f9e2e43fb1e9659b9c6c31a9) applies one fixed patch after independently inflating two marked blocks; cancellation uses the actual marked reads. Here a negative \(j\) and positive \(h^2\) cancel before forgetting the parameters; the resulting tuples are not tournament classes.
* [November fixed-CRT paired-digit bank](https://github.com/eliottcassidy2000/math/commit/6c5db85e1ce0c32a40e7d818be16175c8e2be3ea) tests a locked congruence rail against an actual escape while retaining a different exact step relation. Here the sign switch keeps the original CRT class and the unchanged mixed-height identity, but it does not claim an all-target selector.

The current Slack comparison between joint and separate return defects likewise suggests keeping the common physical parameter through the cancellation rather than combining two projected feasible ranges. No claim about the cyclotomic Smith problem is used here.

## Exact BigInt replay of the endpoint

For each fixture choose a real-height anchor from the defect band, step to a complete square gap, invert its midpoint, and round to the allowed CRT residue. The replay verifies the exact tetrahedral witnesses, the signed norm decoder and a concrete radius cap of \(0.501\sqrt m\).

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
const E=k*k+20n,C=10000n*E*L;
const F=h=>40n*h*h+25n*h+5n;
const W=(n,j,h)=>n*n+j*j+E*h*h+9n*h;
let checked=0;
for(let pow=175n;pow<=205n;pow++)for(let u=1n;u<=9n;u++)for(let v=1n;v<=8n;v++){
 const n=above(10n**pow+u*L,x0+y0,2n*L);
 const j=above(-(60n+2n*v)*n/(k*C*C),y0-x0,2n*L);
 const S=root(n**4n,3n), Y=62n*S/100n-k*n*j;
 const hlow=(root(625n+160n*(Y-5n))-25n)/80n;
 const q=root(W(n,j,hlow))+2n, target=q*q+q;
 const raw=(root(81n+4n*E*(target-n*n-j*j))-9n)/(2n*E);
 const h=above(raw+1n,h0), w=W(n,j,h), D=F(h)+k*n*j, m=w-D+1n;
 const x=(n-j)/2n,y=(n+j)/2n,a=h*k/2n, R=h+a+x;
 const o=[h+a-x,h+a+x,h-a-y,h-a+y,-1n-4n*h], N=5n*T(m)+m*D/2n;
 ok(j<0n&&h*C>=n&&h*C<=2n*n,'signed box');
 ok(mod(x-x0,L)===0n&&mod(y-y0,L)===0n&&mod(D-220n,L)===0n&&mod(m-m0,M)===0n,'CRT');
 ok(60n*S<=100n*D&&100n*D<=70n*S,'narrow defect window');
 ok(root(w)===q&&3n*(w-q*q)>=2n*q+1n&&3n*((q+1n)**2n-w)>=2n*q+1n,'square middle third');
 ok(new Set(o).size===5&&o.every(z=>m+z>=2n&&abs(z)<=R),'actual radius');
 ok(o.reduce((s,z)=>s+z,0n)===-1n&&o.reduce((s,z)=>s+T(m+z),0n)===N,'actual witness');
 ok((1000n*R)**2n<501n**2n*m,'explicit radius 0.501');
 const Q=k*w+2n*(D-5n),z=2n*A*h+B,t=n+j;
 ok(z*z+4n*k*A*t*t===4n*A*Q+B*B,'positive definite norm');
 const P=(D-F(h))/k, d=root(t*t-4n*P);
 ok((t+d)/2n===n&&(t-d)/2n===j,'signed inverse');
 checked++;
}
console.log({checked});
```
