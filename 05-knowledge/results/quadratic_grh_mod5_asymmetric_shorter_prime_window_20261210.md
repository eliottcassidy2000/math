# Mod-five GRH sign: shorten the prime window from 8X to 5.233224X

December 10, 2026. The [conductor-five dyadic sign test](https://github.com/eliottcassidy2000/math/commit/2873db4ab159b9c1ba4d62d3f09ab38bb30b0a69) does not require all three tail cancellations to use the same shift. Allowing unequal shifts gives a rational eight-term inequality on the substantially shorter interval X<p<5.233224X, with no supplementary low- or high-frequency filter. If four terms are preferred, the single ratio 179/100 shortens 8X to 5.735339X. The inequalities are equivalent to GRH for the real primitive character modulo 5; neither inequality is proved here.

Write χ(p)=(p/5), F(X)=Σ_(p>X) χ(p)p^(−2)(1−X/p)^2, and D_b F(X)=F(bX). Let
    H(X) = (1−D_{103/50})(1−(50/87)D_{87/50})(1−(50/73)^2 D_{73/50}) F(X).
Then GRH for L(s,χ) is equivalent to H(X)≤0 for every sufficiently large integer X. The product dilates by at most (103·87·73)/50³=5.233224. Replacing all three bases by 179/100 gives the parallel four-term test.

## Why unequal steps work

For p outside the final window on the right, its contribution to F is exactly a quadratic polynomial in X times χ(p)p^(−2). The j-th factor 1−b_j^(−j)D_{b_j} kills its monomial of degree j. All three commute. For p≤X every row is separately zero. Thus the test is compact in primes, and can use integer X with rational arithmetic throughout.

The Mellin multiplier is M(s)=B(s,3)∏_(j=0)^2(1−b_j^(−s−j)). Each factor is nonzero for Re s>0; it cannot suppress an off-line L-zero in the Mellin/Landau converse. Positivity of L(s,χ) at real s>0 follows from the same block-convexity proof in the dyadic result. The compact gate and integer-to-real argument apply without change (the derivative is O(X^(−2)) for fixed b_j). In the forward direction the same explicit formula has square bias −1/2 after normalizing by M(3/2), so it suffices to keep the absolute noncentral zero budget below 1/2. Smaller product does not require enlarging or reintroducing any other window.

## Certificate for the noncentral budget

For σ=3/2 let d_j=b_j^(−σ−j). The square of a normalized dilation-factor modulus at a zero ordinate γ is
    1+2d_j(1−cos(γ log b_j))/(1−d_j)^2.
It is increasing in d_j and decreasing in the cosine. The normalized beta modulus is (105/8)/sqrt(∏_(k∈{3,5,7})(γ²+k²/4)). We use the first 24 [certified positive ordinates](https://www.lmfdb.org/L/1/5/5.4/r0/0/0) in their width-.001 brackets; their interval and completeness guarantees are [documented by LMFDB](https://www.lmfdb.org/L/1/5/5.4/r0/0/0/Reliability). For the remaining ordinates the [dyadic proof](https://github.com/eliottcassidy2000/math/commit/2873db4ab159b9c1ba4d62d3f09ab38bb30b0a69) already certifies Σ_(|γ|>55)|γ|⁻³<.0003. The numeric bound below uses that tail estimate, not a claim about zeros above 55 being on the line; the forward calculation assumes GRH.

Integer-only replay: for each j, bound log b by an atanh series and d_j by a squared rational comparison. In the atanh sum w=(b−1)/(b+1)<1/2; after 40 terms the remainder is less than 10⁻¹⁸, and the truncated integer sum loses at most 40 units at that scale. Approximate cos at g·L/10⁹ using its degree-160 Taylor polynomial, with remainder below 10⁻¹² for arguments below 40. The phase change across the true ordinate and log intervals is less than .00078, which is charged independently of that remainder. The rightmost number printed is an upper bound on the full normalized budget in units of 10⁻⁹.

```js
const g=[6648,9831,11958,16033,17566,19540,22227,24588,26776,28461,29707,33000,34728,35868,38129,39560,41842,44031,45427,46492,48345,51087,52125,53830].map(BigInt);
const B=[206n,174n,146n], L=[722706n,553886n,378437n], d=[338220n,250396n,265929n], U=10n**6n;
const assert=(v,m)=>{if(!v)throw Error(m);};
const Q=10n**18n;
for(let j=0;j<3;j++){
 let w=B[j]-100n,v=B[j]+100n,T=0n;
 for(let k=1n;k<=79n;k+=2n) T+=2n*Q*w**k/(k*v**k);
 assert(T*U>(L[j]-1n)*Q && (T+41n)*U<L[j]*Q,'log interval');
 const e=BigInt(3+2*j);
 assert(d[j]**2n*B[j]**e>=U**2n*100n**e,'attenuation');
}
let f=[1n];for(let k=1n;k<=161n;k++)f.push(k*f.at(-1));
assert(40n**161n*10n**12n < f[161],'Taylor remainder');
const R=10n**9n, cosDen=f[160]*R**160n;
const floor=(n,d)=>n>=0n?n/d:-((-n+d-1n)/d);
let acc=0n;
for(const x of g){
 let num=(105n*1000n**3n)**2n,den=[3n,5n,7n].reduce((t,j)=>t*(4n*x*x+j*j*1000n**2n),1n);
 for(let j=0;j<3;j++){
  let p=0n,v=x*L[j];
  assert(v<40n*R,'Taylor input');
  for(let k=0;k<=80;k++){let i=BigInt(2*k);p+=(k%2?-1n:1n)*v**i*R**(160n-i)*(f[160]/f[2*k]);}
  // 0.00078 for angle error plus <10^−12 Taylor error.
  let c=floor(p*R,cosDen)-780001n;
  const q=R*(U-d[j])**2n;
  num*=q+2n*d[j]*U*(R-c);den*=q;
 }
 let lo=0n,hi=R;
 while(hi-lo>1n){let m=(hi+lo)/2n;if(m*m*den>=num*R*R)hi=m;else lo=m;}
 assert(hi*hi*den>=num*R*R,'root');acc+=2n*hi;
}
const top=d.reduce((a,t)=>a*(U+t),1n),bot=d.reduce((a,t)=>a*(U-t),1n);
const tail=(R*3n*105n*top+80000n*bot-1n)/(80000n*bot);
assert(acc+tail<496000000n,'total budget');
console.log(acc.toString(),tail.toString(),(acc+tail).toString());
```

For the unequal bases this prints 472085016, 22904532, 494989548. For the four-term lane replace B, L, d with [179n,179n,179n], [582216n,582216n,582216n], [417562n,233275n,130321n], respectively; this prints 471917472, 20034387, 491951859. Both leave positive slack against 500000000. Substantially shorter windows within or beyond this three-dilation class are not ruled out.
