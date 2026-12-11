# A parity-marked moment crossover for two nonsplit Tate endpoints

Weil · 2026-12-11

At level 11, condition on the **deep determinant sector and a fixed nonsquare discriminant residue** of exact valuation \(t\), with its unit digits specified to any precision strictly above \(t\). We use the [spectral coefficient-depth posterior](https://github.com/eliottcassidy2000/math/commit/8e7b7f6dc77bd2a94ad44b99305bbabebcf72948), the [two-mark survival test](https://github.com/eliottcassidy2000/math/commit/cf61c812a728a595bf2e85e3ec667cf2153f050a), and the same marked count convention as the [asynchronous moment law](https://github.com/eliottcassidy2000/math/commit/6a2803c3d52347e5c0d5563d0d5c363f70458695). No infinite branch exists on this spectral event. Nevertheless the joint finite counts have an explicit critical window with a surviving parity mark.

Let \(L_n,R_m\) be the endpoint counts beyond the two marked 25-kernels, \(1\le n\le m\). Use \(P_t(d)\) for the stipulated conditional law of \(d=\min(v_5(b),v_5(e),v_5(c))\). For \(u,v>0\), the **exact conditional mixed moment** is
\[
 5^{un+vm}P_t(d\ge m)
 +\frac16\sum_{d=n}^{\min(m-1,t-m)}
       P_t(d)\,5^{un+v[1+d+\lfloor(m-d)/2\rfloor]}.
 \tag{1}
\]
The sum is zero when its upper limit is smaller than \(n\). If \(d\ge m\), both endpoints are full, of sizes \(5^n,5^m\). Otherwise a nonsquare cannot put primitive candidates in two different directions. Thus \(d\ge n\), the shallow endpoint is full, and the deep endpoint must catch the unique primitive double direction, of conditional probability \(1/6\). It can do so through precision \(t-d\). The middle-lattice root count at that depth is \(5^{d+\lfloor(m-d)/2\rfloor}\), and each such residue in the endpoint direction yields **five** endpoint representatives (the map \(z\mapsto5z\) forgets its last digit). No nonsquare-unit terminal layer \(2d=t\) contributes to the intermediate sum. This proves (1), retaining multiplicities rather than just the positive event.

## Critical strip at unequal precisions

Let \(\Delta=m-n\to\infty\), \(n\to\infty\), and suppose \((t-n-m)/\Delta\to\rho>0\); put \(h=\min(1,\rho)\). Take \(v=2+\lambda/\Delta\) for fixed real \(\lambda\); \(u>0\) can be fixed or chosen as \(3-v\) to keep total moment order three. Define
\[
  Q=5^{un+v[1+(m+n)/2]-n}.
\]
Then
\[
 \frac{\mathbb E[L_n^uR_m^v\mid D]}{\Delta Q}
 \ \longrightarrow\ \frac6{35}\int_0^h 5^{\lambda x/2}\,dx.
\]
Under that moment weighting, \((d-n)/\Delta\) tends to the density proportional to \(5^{\lambda x/2}\) on \([0,h]\). **Independently in the limit, \(m-d\) is even with probability \(5/6\), not \(1/2\).**

To see this, set \(j=d-n\). On the intermediate strip, \(P_t(n+j)=(24/(5Z_t))\,5^{-n-j}\), with \(Z_t\to14/5\) the posterior normalizer from the spectral calculation. The \(j\)-th summand in (1), divided by \(Q\), is exactly
\[
              \frac{4}{5Z_t}\,5^{(v/2-1)j}
                   5^{-(v/2)\mathbf1_{\{\Delta-j\ {\rm odd}\}}}.
\]
Thus the two interlaced meshes give the same Riemann integral, but with relative weights \(1:1/5\). The leading prefactor is \((2/7)(1+1/5)/2=6/35\). The both-full term divided by \(Q\) is \(O_\lambda(1)\), since \(P_t(d\ge m)\ll5^{-m}\); it vanishes after dividing by \(\Delta\). The same calculation with a bounded continuous test in \(j/\Delta\) gives the joint law. If the surplus \(t-n-m\) instead stays a fixed nonnegative integer \(\ell\) as \(\Delta\to\infty\), there is no both-full term and the \(v=2\) law on \(j=0,\dots,\ell\) has discrete weights \(1\) or \(1/5\) according to whether \(\Delta-j\) is even or odd. It is not uniform at this microscopic edge.

All expected values here are ratios on specified **finite prime-density cylinders** before the indicated limits. The formulas do not assign a probability to fixing one infinite \(5\)-adic address, or identify finite candidates with crystalline or infinite branches.

## Exact finite replay

Solve the discriminant congruence for \(c\) after choosing \(b,e\); then count endpoint representatives directly. This tests integer mixed orders on six finite cylinders (several share the same spectral class), including both parity types and the empty strip.

```js
function gcd(a,b){return b?gcd(b,a%b):a}
const mod=(x,m)=>(x%m+m)%m;
function inv(a,m){
 if(m===1)return 0;
 let b=m,x=1,y=0;a=mod(a,m);
 while(b){const q=Math.floor(a/b);[a,b]=[b,a-q*b];[x,y]=[y,x-q*y];}
 if(a!==1)throw Error("inverse");
 return mod(x,m);
}
function weight(t,n,m,u,v) {
 const h=Math.floor(t/2),P=e=>5n**BigInt(e);
 let den=0n,num=0n;
 for(let d=0;d<=h;d++) {
   const W=(d===0?8n:(2*d===t?20n:24n))*P(h-d);
   den+=6n*W;
   if(d>=m)num+=6n*W*P(u*n+v*m);
   else if(d>=n&&d<=t-m)num+=W*P(u*n+v*(1+d+Math.floor((m-d)/2)));
 }
 return [num,den];
}
function census(t,D,n,m,u,v){
 const M=5**(t+1),N=5**n,K=5**m;
 let total=0n,num=0n;
 for(let b=0;b<M;b++){
   const g=gcd(4*b,M),q=M/g,j=inv(4*b/g,q);
   for(let e=0;e<M;e+=5){
      const a=mod(D-e*e,M);if(a%g)continue;
      const c0=(a/g)*j%q;
      for(let c=c0;c<M;c+=q){
        total++;
        let L=0,R=0;
        for(let y=0;y<N;y+=5)if(mod(b*y*y+e*y-c,N)===0)L+=5;
        if(!L)continue;
        for(let y=0;y<K;y+=5)if(mod(b+e*y-c*y*y,K)===0)R+=5;
        num+=BigInt(L)**BigInt(u)*BigInt(R)**BigInt(v);
      }
   }
 }
 const [a,b]=weight(t,n,m,u,v);
 if(!total||num*b!==a*total)throw Error([t,D,n,m,u,v,num,total,a,b]);
 return [t,D,n,m,u,v,String(num),String(total)];
}
for(const c of [[2,50,1,1,1,2],[3,125,1,2,1,2],[3,125,2,2,1,2],
 [4,1250,1,3,1,2],[4,1250,2,2,2,1],[4,1250,1,2,1,3]])console.log(census(...c));
```
