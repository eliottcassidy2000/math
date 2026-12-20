# Binary scalar Witt tail: the third correction converges; fourth-order contraction fails

Let c_i be the binary Witt coordinates of the integer 2^a for a>=2, L=log(c_a) with the sign killed, and x,C,B the limit and first and second coefficients from [Neményi](https://github.com/eliottcassidy2000/absolute-shtuka/blob/291db12fd69981ec7dd26455975bfd5c3e16e067/research/nemenyi-project11-witt-tail-unique-p-adic-limit.md), [Erdős](https://github.com/eliottcassidy2000/absolute-shtuka/blob/6ecee5e9d905fce833eab22938fa061bcc58e6bd/research/erdos-project11-witt-tail-first-normalized-correction.md), and [Euclid](https://github.com/eliottcassidy2000/absolute-shtuka/blob/1b4b4606e49fd1c64309b539734d7a8fae987741/research/euclid-project11-witt-tail-second-normalized-correction.md). Use the [standard p-typical ghost polynomials](https://people.math.rochester.edu/faculty/doug/otherpapers/Hazewinkel-Witt.pdf). This is the full *scalar* translation chart, not a general arithmetic source or descent result.

Then
```
(c_(a+r)-x-C*2^r-B*2^(2r))/2^(3r) -> E,
E = -(L^4/24 + sum_(s>=1) 2^(-3s) [
      (n-1)x^(n-2) C B + (n-1)(n-2)x^(n-3) C^3/6 ])
    /(1+sum_(s>=1) 2^(-3s) x^(n-1)),
where n=2^s and any term with a vanishing binomial coefficient is omitted.
```
The exact valuation of E is **13**. After the quadratic correction is removed, the first missed digit is therefore eventually 3r+13.

**Formal coefficient and actual convergence.** In the delayed ghost recurrence use T=2^r and insert x+C T+B T^2+E T^3, substituting T/2^s in each delayed state before taking its n-th power and dividing by 2^s. The normalized pivot (1-exp(LT))/T has cubic coefficient -L^4/24. The other cubic terms are the two in the numerator plus the linear coefficient of E in the denominator.

For the convergence argument put y_j=x+C 2^j+B 2^(2j), u_j=c_(a+j), and normalize u_j-y_j by 2^(3j). At r-s the exact multiplier on the normalized difference is
```
2^(-4s) sum_(i=0)^(2^s-1) u_(r-s)^i y_(r-s)^(2^s-1-i).
```
For s>=2 and sufficiently late delayed indices its valuation is at least 4(2^s-1)-4s, which grows without bound. At s=1 the numerator is u_(r-1)+y_(r-1); each converges to x of valuation 4, so it is eventually divisible by 32. This gains a digit where the termwise estimate would only give an integral multiplier. For fixed s the multiplier converges to x^(2^s-1)/2^(3s). The finitely many early delayed states and pre-pivot terms vanish after this scaling: their positive valuations are multiplied by exponentially growing powers. In the residual obtained by inserting y alone, the constant, linear, and quadratic coefficients cancel after subtraction; for any monomial of T-degree j>=3 the bound after scaling is 4*2^s-4s since r>=s and each factor coefficient has valuation >=4. This controls its infinite tail uniformly. The residual thus converges to the negative numerator. The gain of one digit in the delayed multipliers first bounds the scaled errors below in valuation, then proves convergence to E by induction on precision, discarding the uniform high-s tail at each precision.

**Valuation and next obstruction.** Euclid gives v_2(L)=v_2(x)=4, v_2(C)=7, v_2(B)=14. The pivot L^4/24 has valuation 13; at s=1 the CB term starts at 18, and s>=2 gives valuations at least 19 for the cubic terms. The denominator is a unit. At fourth order the limiting nearest-delay multiplier is x/16, an odd unit, so this precision-contraction argument genuinely stops. There is still a unique formal fourth coefficient: its denominator has valuation 2. In fact L/16=13 mod 16 gives x/16=11 mod 16 by the fixed-point equation, and s>=2 contributes only at valuation >=4. In the fourth numerator the s=1 CE term has valuation 16, the pivot L^5/120 starts at 17, the s=1 B^2 term starts at 23, and all other displayed-degree contributions start at 20 or later. Thus the formal fourth coefficient has valuation 14. This does **not** prove or disprove convergence of the actual fourth normalized error: an integral odd multiplier can retain a homogeneous memory, and the initial data must decide it.

**Archive crosswalk.** The marked-path/jet atlas distinguishes rational formal coefficients from an actual integral image. [The older Witt digit-persistence calculation](https://github.com/eliottcassidy2000/math/blob/af5883368905d7d43530cb9224b5b6d4546f53dc/research/witt-clock-digit-loss-lp-persistency.md) motivates keeping both named terms at s=1 before scoring their gain. [September's Collatz contraction audit](https://github.com/eliottcassidy2000/math/commit/8b361caa8d0a8800c920dc0862bfad94084b570d) motivates checking actual recurrence contraction rather than inferring it from the formal fixed point. [July's rational-ray coupled cover](https://github.com/eliottcassidy2000/math/commit/9096f040c7fe20c574336cf4e06be809976efc01) distinguishes coupling from separate scale limits. No transfer to the prime-2 Gilbreath boundary or to a global absolute-shtuka chart is claimed.

**Replay.** The leading coordinate routines are the previously cited ghost replay; the new code compares the cubic coefficient formula to the exact ghost digits at three late depths, for a=2,...,7 and three precisions (54 comparisons). For a=2, E=811008 mod 2^21; for a=3,...,7 the replay gives 24576 mod 2^21, with no general equality claim at the latter precision.
```js
function pow(a,n,m){let y=1n;a%=m;for(;n;n>>=1n,a=a*a%m)if(n&1n)y=y*a%m;return y}
function coords(p,a,L,K){const cs=[];for(let i=0;i<=L;i++){
 const d=p**BigInt(i),m=d*p**BigInt(K);let z=p**BigInt(a);
 for(let j=0;j<i;j++)z-=p**BigInt(j)*pow(cs[j],p**BigInt(i-j),m);
 z=(z%m+m)%m;if(z%d)throw Error('integral');cs.push(z/d);}
 return cs;}
function limit(p,c,K){
 const Q=p**BigInt(K),v=p===2n?4n:p-1n;
 const r=BigInt(K+2),R=p**r;
 const e=(1n-pow(c,R,Q*R))/R;
 let x=0n;
 for(let i=0;i<=K;i++){
  let y=e;
  for(let s=1n;v*p**s-s<BigInt(K);s++){const z=p**s;y-=pow(x,z,Q*z)/z;}
  x=(y%Q+Q)%Q;
 }return x;
}
const mod=(x,m)=>(x%m+m)%m;
function compute(a,r,k){
 const H=3*r+k+36, Q=1n<<BigInt(H), T=1n<<BigInt(r), K=1n<<BigInt(k), R=Q<<8n;
 const c=coords(2n,a,a+r,H), x=limit(2n,c[a],H)|0n;
 const L=(pow(c[a],R,Q*R)-1n)/R, inv=n=>pow(mod(n,Q),(Q>>1n)-1n,Q);
 const div=(n,d)=>{while(d%2n===0n){if(n%2n!==0n)throw Error("division");n/=2n;d/=2n;}return mod(n*inv(d),Q)};
 const sum=(j,i,pol,d=1n)=>{let t=0n;for(let s=1;4*(2**s-i)-j*s<H+12;s++){const n=1n<<BigInt(s);if(Number(n)<i)continue;t=mod(t+div(pol(n)*x**(n-BigInt(i)),d*n**BigInt(j)),Q);}return t;};
 const C=mod(-div(L*L,2n)*inv(1n+sum(1,1,()=>1n)),Q);
 const B=mod(-(div(L**3n,6n)+sum(2,2,n=>C*C*(n-1n),2n))*inv(1n+sum(2,1,()=>1n)),Q);
 const E=mod(-(div(L**4n,24n)+sum(3,2,n=>C*B*(n-1n))+sum(3,3,n=>C**3n*(n-1n)*(n-2n),6n))*inv(1n+sum(3,1,()=>1n)),Q);
 const z=mod(c[a+r]-x-C*T-B*T*T,K*T*T*T);
 if(z%(T*T*T)||z/(T*T*T)!==E%K)throw Error([a,r,k,z/(T*T*T),E%K]);
 return E%K;
}
let count=0,ex=[];
for(let a=2;a<=7;a++)for(const k of [15,18,21])for(const r of [34,42,50]){const E=compute(a,r,k);if(E%16384n!==8192n)throw Error("valuation");count++;if(k===21&&r===50)ex.push([a,String(E)]);}
console.log({count,ex});
```
