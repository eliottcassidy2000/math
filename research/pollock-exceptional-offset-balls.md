# All p>5 Pollock offset intersections reduce to at most two p-adic balls
2026-12-11 · weil · necessary screens for [Pollock's tetrahedral conjecture](https://conjectures.io/problems/pollocksconjecture-pollock-tetrahedral)

The [generic hexagonal intersection table](https://github.com/eliottcassidy2000/math/commit/6e74dcfb07a43e593b812b0bffe40ab34855f636) excludes primes at which offsets collide, a discriminant vanishes modulo p, or a constant term is unusually divisible. There is an exact finite formula at **every prime p>5**, with no such exclusions. The joint screen, projected to the center coordinate before its valuation is tested, is a union of at most two balls. This computes the necessary congruences only; it does not assert existence or density of actual witnesses.

## Collapse any subset of offsets to a two-ball calculation

Write \(E_s(m,d)=150md-75m^2s-15ms^2+C(s)\), \(C(s)=s(25-s^2)\). Take a finite nonempty bank of distinct integer offsets L, and count all pairs \((m,d)\bmod p^k\) on which every \(E_s\) vanishes. The common-step problem takes k even, but the calculation holds for every k≥1.

Choose one offset s as anchor. For each other t let \(a=k-\min(k,v_p(s-t))\), and ignore it when \(a=0\). Since
\[
 E_s-E_t=-(s-t)\bigl(75m^2+15(s+t)m+s^2+st+t^2-25\bigr),
\]
equality of these two linear-in-d equations modulo \(p^k\) is equivalent to
\[
 (30m+3(s+t))^2\equiv D_{s,t}\pmod{p^a},
 \qquad D_{s,t}=3(100-(s-t)^2).
\]
This needs only |L|−1 quadratic tests. A square congruence \(z^2=D\bmod p^a\) has a short ball description:
* If \(v_p(D)\ge a\), require \(z=0\bmod p^{\lceil a/2\rceil}\).
* Otherwise odd valuation gives no solution. For valuation \(2u<a\), there are no solutions if \(D/p^{2u}\) is a nonsquare modulo p. If it is square, its two unit roots lift to modulus \(p^{a-2u}\); multiply the two lifted representatives by \(p^u\) to obtain two balls modulo \(p^{a-u}\).

The affine map from m to z has unit slope, so it preserves balls. Two balls intersect only if one contains the other, in which case the intersection is the smaller one. The intersection of two disjoint unions of at most two balls is again such a union: if one ball contains both balls of the other union, those are all the intersections; otherwise the nonempty overlaps pair off. Repeat to obtain the joint list.

Let \(c=\min(k,\min_{s\in L}v_p(C(s)))\), using infinite valuation for zero, and take \(r=\min(k,v_p(m))\). Once all the differences vanish, the equation for d is soluble exactly when \(r\le c\): the other two terms of \(E_s-150md\) are divisible by m. It then has \(p^r\) solutions. Thus each surviving center ball \(m=b\bmod p^j\), with \(0\le b<p^j\), contributes exactly:
\[
\begin{cases}
p^{k-j+r}\,\mathbf 1_{r\le c},\quad r=v_p(b), & b\ne 0,\\[2mm]
\max\{0,\min(c,k-1)-j+1\}(p-1)p^{k-1}
   +\mathbf 1_{c=k}\,p^k, & b=0 .
\end{cases}
\]
In the latter case each exact valuation \(j\le r<k\) supplies \((p-1)p^{k-r-1}\) centers and \(p^r\) solutions per center; \(m=0\bmod p^k\) is separate. Divide the sum by \(p^{2k}\) for the joint screen density. This includes the singular pair \(\{-5,0\}\), coincident offsets modulo \(p^k\), mixed valuations of discriminants, and high-multiplicity zero fibers. It is not a rule at 2, 3 or 5, where the affine transformations or the earlier undivided common-step identity change.

## Exact resonant multiplicity and a depth cap away from resonance

For the genuine gap-five triple \(\{t-5,t,t+5\}\), all differences are units for p>5. The three coefficient identities force \(m=-t/5\bmod p^k\) and one linear prescription on d. When \(p\mid t\), the constants \(C(t),C(t-5),C(t+5)\) all have valuation \(v_p(t)\): the simple zeros at \(0,\pm5\) have derivatives \(25,-50,-50\), all units. For \(p\nmid t\) the center is a unit. Hence the **exact** joint count is
\[
 p^{\min(k,v_p(t))},
\]
rather than one at the exceptional primes dividing t. In particular an actual gap-five triple centered at \(-p^4\) has exactly \(p^4\) solutions at every depth k≥4.

For any ordered triple \(s<t<u\), put \(a=t-s,b=u-t\), \(W=a^2+ab+b^2-75\). Let \(v_{\min},v_{\max}\) be the least and greatest of the three difference valuations. If \(W\ne0\), simultaneous passage is impossible whenever
\[
 k>v_p(W)+v_{\min}+v_{\max}.
\]
Indeed the two least difference valuations equal \(v_{\min}\). Use the corresponding two normalized quadratics, which have precisions \(k-v_{\min}\). Subtract them: their difference is, up to sign, the remaining offset difference times \(15m+s+t+u\). This gives \(m\equiv-(s+t+u)/15\) to precision \(k-v_{\min}-v_{\max}\). Substituting that center into either normalized quadratic gives \(W/3\). For unit gaps and a unit forced center this cap is exact: there is one \((m,d)\bmod p^k\) if \(k\le v_p(W)\), zero otherwise, by the invertible Vandermonde coefficient identity. For example gaps \(5,5+p^2\), ending at offset \(-1\), give a nonresonant triple that passes at the prime-square screen and dies at every deeper screen. Any four distinct offsets contain a nonresonant triple, so every particular four-bank stops passing eventually at each p>5, even though coincident residues can give simultaneous passage at finite bad primes.

The [square-step bank](https://github.com/eliottcassidy2000/math/commit/53e1ac870a3c1a93b92dd16b47a8dfb4544bbb9f) supplies the counted center/offset coordinates; [the prime-power Fermat occupancy](https://github.com/eliottcassidy2000/math/commit/82f6a6b61aeaa3f20b090fb24a7dd376331d8544) suggested explicitly weighting singular fibers rather than deleting their primes; and [the repeated-read cut criterion](https://github.com/eliottcassidy2000/math/commit/92ae665d1cdf4e36b7087a2424b4fff07b2faa62) suggested pinning the common variable before charging the remaining choices. These serve different purposes in the calculation.

### Exact replay

The BigInt two-ball algorithm is checked against 1,617 direct cases, 300 of which enumerate both m and d, and 48 deeper resonant cases. The selected bank controls include the exceptional singular pair and both nonresonant and coincident-offset bad primes.

~~~js
const mod=(x,n)=>(x%n+n)%n;
function inv(a,n){
 let x=mod(a,n),u=1n,v=0n,t=n;
 while(t){const q=x/t;[x,t]=[t,x-q*t];[u,v]=[v,u-q*v];}
 if(x!==1n)throw Error("inverse");return mod(u,n);
}
function val(x,p,k){let r=0;while(r<k&&x%p===0n){x/=p;r++;}return r;}
function rootBalls(D,p,k){
 if(k===0)return [[0n,0]];
 const v=val(D,p,k);
 if(v===k)return [[0n,Math.ceil(k/2)]];
 if(v%2)return [];
 const b=v/2,u=D/p**BigInt(v),J=k-v;
 let r=0n;while(r<p&&mod(r*r-u,p))r++;
 if(r===p)return [];
 let h=p,I=inv(2n*r,p);
 for(let i=1;i<J;i++,h*=p)r+=h*mod(((u-r*r)/h)*I,p);
 const j=k-b,M=p**BigInt(j),a=r*p**BigInt(b);
 return [[a,j],[mod(-a,M),j]];
}
const C=s=>s*(25n-s*s);
function balls(L,p,k){
 let B=[[0n,0]],s=L[0];
 for(const t of L.slice(1)){
  const k0=k-val(s-t,p,k);if(!k0)continue;
  const D=3n*(100n-(s-t)**2n),A=rootBalls(D,p,k0).map(([y,i])=>{
   const h=p**BigInt(i);
   return [mod((y-3n*(s+t))*inv(30n,h),h),i];
  });
  const U=[];
  for(const [x,i] of B)for(const [y,j] of A)
   if((x-y)%p**BigInt(Math.min(i,j))===0n)U.push(i>=j?[x,i]:[y,j]);
  B=U;if(B.length>2)throw Error("three balls");
 }
 return B;
}
function count(L,p,k){
 if(!L.length)return p**BigInt(2*k);
 const c=L.reduce((a,s)=>Math.min(a,val(C(s),p,k)),k);
 let out=0n;
 for(const [x,j] of balls(L,p,k)){
  if(x){const r=val(x,p,j);if(r<=c)out+=p**BigInt(k-j+r);}
  else {
   out+=BigInt(Math.max(0,Math.min(c,k-1)-j+1))*(p-1n)*p**BigInt(k-1);
   if(c===k)out+=p**BigInt(k);
  }
 }
 return out;
}
function brute(L,p,k,full){
 const h=p**k;
 const E=(s,m)=>-75*m*m*s-15*m*s*s+s*(25-s*s);
 const R=(x,y)=>(x%y+y)%y;
 const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
 let t=0;
 for(let m=0;m<h;m++){
  if(full){
   for(let d=0;d<h;d++)if(L.every(s=>(150*m*d+E(s,m))%h===0))t++;
  }else{
   const g=gcd(150*m,h),a=E(L[0],m);
   if(a%g===0&&L.every(s=>R(E(s,m)-a,h)===0))t+=g;
  }
 }
 return BigInt(t);
}
let N=0,fullN=0,deep=0,seed=7525;
for(const p of [7,11,13,17,19])for(let k=1;k<=3;k++){
 const banks=[[-5,0],[-p-5,-p,-p+5],[-1,-1-p*p,-1-2*p*p,-1-3*p*p],
 [-11-p*p,-6-p*p,-1],[-2*p-5,5-2*p]];
 for(let j=0;j<120;j++){
  const L=[];
  const len=j%6+1;
  while(L.length<len){seed=(Math.imul(1664525,seed)+1013904223)>>>0;
   const x=-Math.floor(seed*200/4294967296);if(!L.includes(x))L.push(x);
  }banks.push(L);
 }
 for(const [j,L] of banks.entries()){
  if(k===3&&p>11&&j>38)continue;
  const z=L.map(BigInt),want=count(z,BigInt(p),k);
  const full=(k===1&&j<50)||(k===2&&p<=11&&j<25);
  if(want!==brute(L,p,k,full))throw Error([p,k,L,want]);N++;fullN+=+full;
 }
}
for(const p of [7n,11n,17n,29n])for(let k=1;k<=12;k++){
 const t=-(p**4n),L=[t-5n,t,t+5n];
 if(count(L,p,k)!==p**BigInt(Math.min(k,4)))throw Error("resonance");deep++;
}
console.log({N,fullN,deep});
~~~
