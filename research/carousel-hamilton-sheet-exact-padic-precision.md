# The determinant and Hamilton sheet reads have an exact p-adic distance law

**Dec 12, 2026.** On the real twin/antipodal interpolation at n≡2 mod 4, n≥6, the determinant and fourth Hamilton coefficient recover the physical parameter s∈[0,1]. Over a p-adic ring their joint read need not be injective. There are exactly two possible *exceptional* sheet values, governed by the single board-order discriminant 2n−3. The following formula measures finite precision on and off that exceptional locus.

Use p=s(1−s) for the symmetric coordinate, z=1−2s, and write D=2n−3. Let H₄ be the quartic coefficient of the unnormalized Hamilton-order sum divided by n(n−4)!. Define ν=v_ℓ. For any distinct s,s'∈Z_ℓ at **every** prime ℓ,
```
min(ν(p(s)−p(s')), ν(H₄(s)−H₄(s')))
  = ν(s−s') + min(ν(1−s−s'), ν(D−(1−2s)²)).
```
This compares normalized coordinates: the [spectral inverse](https://github.com/eliottcassidy2000/math/commit/62578f20694e160d575edc4cb93edb8b394e64ef) gives p after removing its known valuation scale. Alternatively the [Hamilton-only inverse](https://github.com/eliottcassidy2000/math/commit/810873c9800d9850a5c777de6812f0675fe480bb) obtains p using the quadratic Hamilton read.

## Polynomial calculation

Write N=n−2 and L=N−2p. The balanced quartic contraction gives H₄=(n−7)L²/2+3P/n−J/n, where P is the sum of fourth entry powers and J is the signed row-overlap term. In the consecutive-twin alignment the two marked matchings have entry magnitudes s and 1−s, with all other off-diagonal magnitudes one. Hence P/n=N−4p+2p². The corresponding row inner products are L−2s² and −L+2(1−s)². Summing them with the squared-edge masks, as in [Euler’s sheet test](https://app.slack.com/archives/C0CR5PHT4LR/p1797054328931759), gives J/n=−L−z(N+2p). Thus
```
H₄=E(p)+K,  E(p)=(n−7)L²/2+3(N−4p+2p²)+L,
K=z(N+2p)=z(D−z²)/2.
```
E is an integer polynomial in p since L has even coefficients. Subtracting E(p) is a bijective triangular change of paired reads and does not affect their congruence precision, even at 2.

Now p(s)−p(s')=(s−s')(1−s−s'), and K(s)−K(s')=−(s−s')[D−z²−zz'−z'²]. The latter bracket differs from D−z² by −z'(z+z'), a multiple of 1−s−s'. This proves the exact valuation formula, including when an entire difference vanishes.

## Exact ambiguity and minimal read precision

The paired read is injective except for s and 1−s with (1−2s)²=D and s≠1−s; over an odd local field this exceptional pair exists precisely when D is a square. Both exceptional roots lie outside the physical real interval, since D>1. At 2, D≡1 mod 8, so the formal dyadic square roots exist and correspond to opposite parities of s.

At an odd prime let a=ν(z), c=ν(D−z²), and want s modulo ℓ^k. The smallest common output depth of the two normalized reads that determines it is
```
h_min =
  k + min(k−1,c),                     if a≥k,
  max(k+min(a,c), a+c+1),              if a<k.
```
The value infinity means the exceptional opposite sheet is exactly indistinguishable at that target depth. To prove this, take the maximum separation valuation over competitors with b=ν(z−z')<k and add one. If b<a then ν(z+z')=b, giving b+min(b,c). If b>a then ν(z+z')=a, giving b+min(a,c). At b=a the possible maximum is a+c, attained by z'=−z. These cases give the formula, also when there is no b>a available.

Thus:
- If D is a unit nonsquare modulo an odd prime, the joint read is a global isometry.
- If D is a nonsquare in Q_ℓ but e=ν(D)>0, a worst-case overhead of e digits is necessary and sufficient. No z can give c>e; an opposite pair of highly divisible nonzero z attains c=e and hence separation overhead e. For e=1 the overhead occurs on the midpoint residue class (for k≥2) and nowhere else.
- If D is a unit square at an odd prime, the worst-case overhead is unbounded, but at a Haar-uniform physical parameter in Z_ℓ its mean is exactly 2ℓ^(−k)/(1−1/ℓ). Indeed only the two unit-root charts contribute: there h_min=max(k,c+1) and Pr(c≥j)=2ℓ^(−j) for j≥1. This shows where the exact determinant sheet collision is removed and where a second observable is still locally blind.

This is a valuation law on one interpolation, not a reconstruction from spectral data on general tournaments.

## Exact replay

Directly check the normalized quartic from the Gram formula on actual interpolation matrices; then check valuations and finite minimal read depths in the integral chart:
```js
const mod=(x,N)=>(x%N+N)%N;
function read(n,s){
 const p=s*(1-s),z=1-2*s,N=n-2,L=N-2*p;
 const E=(n-7)*L*L/2+3*(N-4*p+2*p*p)+L;
 return [p,E+z*(N+2*p)];
}
let gram=0,metric=0;
for(const n of [6,10,14,18,22,26,42])for(let s=-3;s<=4;s++){
 const A=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>{
  const m=n/2,v=mod(j-i,n),u=mod((j>>1)-(i>>1),m);
  const anti=!v||v===m?0:v<m?1:-1,tw=!u?0:u<=m>>1?1:-1;
  return s*anti+(1-s)*tw;
 }));
 let M=0,W=0,P=0,J=0;
 for(let i=0;i<n;i++){
  let e=0;for(let j=0;j<n;j++){
   let a=A[i][j]**2;e+=a;P+=a*a;
   J+=a*A[i].reduce((z,b,k)=>z+b*A[j][k],0);
  }
  W+=e*e;M+=e;
 }
 if((M*M-7*W)/2+3*P-J!==n*read(n,s)[1])throw Error([n,s]);
 gram++;
}
const v=(x,p)=>{if(x===0)return Infinity;let d=0;while(x%p===0){x/=p;d++;}return d;};
for(const n of [6,10,14,18,22,26,42])for(const p of [2,3,5,7])for(let s=-30;s<=30;s++)for(let y=-30;y<s;y++){
 const a=read(n,s),b=read(n,y);
 const actual=Math.min(v(a[0]-b[0],p),v(a[1]-b[1],p));
 const expect=v(s-y,p)+Math.min(v(1-s-y,p),v(2*n-3-(1-2*s)**2,p));
 if(actual!==expect)throw Error([n,p,s,y,actual,expect]);metric++;
}
console.log({gram,metric});
let recover=0;
for(const n of [6,10,14,18,26])for(const ell of [3,5,7])for(let d=1;d<=2;d++){
 const N=ell**4,vv=x=>Math.min(4,v(x,ell)),vals=Array.from({length:N},(_,s)=>read(n,s));
 for(let s=0;s<Math.min(N,80);s++){
  let a=vv(1-2*s),c=vv(2*n-3-(1-2*s)**2),h=a>=d?d+Math.min(d-1,c):Math.max(d+Math.min(a,c),a+c+1);
  let found=0;for(let t=0;t<N;t++)if((t-s)%ell**d!==0)
   found=Math.max(found,Math.min(vv(vals[s][0]-vals[t][0]),vv(vals[s][1]-vals[t][1]))+1);
  if(found!==Math.min(5,h))throw Error([n,ell,d,s,found,h]);recover++;
 }
}
console.log({recover});
```
