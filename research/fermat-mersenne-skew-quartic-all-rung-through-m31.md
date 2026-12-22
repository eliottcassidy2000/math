# All-rung coprimality for the Mersenne skew quartics through exponent 31

22 December 2026. Let b=2^m−1 with m odd and 5≤m≤31, D_b(T)=T^4+8T^3+bT²−8T+1, and T=2^(n−1). **All fourteen coefficients satisfy gcd(D_b(T), F_n)=1 for every n≥2.** This extends [Riemann's infinite positive-basin result](https://app.slack.com/archives/C0CR5PHT4LR/p1797945244666249) using [Heraclitus's negative-terminal theorem](https://github.com/eliottcassidy2000/math/blob/084e9691a18766e0a90eebe0fc6c73056bbd0fd0/research/heraclitus-fermat-skew-quartic-negative-terminal-census-1024.md), together with the orbit-index synchronization suggested by [Hardy's negative-basin closure](https://app.slack.com/archives/C0CR5PHT4LR/p1797945253881359). This is not the Fermat-prime count.

## Negative terminals

A hypothetical prime divisor for n≥4 has 1+64xy, x=2^(n−4) and y≥1, lying on x²+y²−Ixy+x+y=(I−b)/64 with integer I≥3. The positive branch is excluded by Riemann: the cubic f(X)=X³+8X²+bX−8 has N(θ)=8 and N(θ+8)=2^(m+3), both supported at the even-root prime above 2. The quotient θ^(m+3)/(θ+8)^3 supplies the nonsquare rank-one unit in the other split coordinates. Cubing an alleged norm solution removes the need for a norm-two generator. In the zero branch strict descent to (0,0) contradicts positivity. The whole-quartic branch is impossible since D_b(T) is a multiple of 3 greater than 3.

In the negative branch write h=(b−I)/64>0. An exhaustive search needs only I≡b mod64, I≥3 and y≥1 with I(64y²+1)≤b+128y²+128y. This is exactly the terminal bound (I−2)y²−2y≤h. For y satisfying the inequality, test that the discriminant Δ=(Iy−1)²−4(y²+y+h) is a nonnegative square and x=(Iy−1−√Δ)/2 is integral and at least y. The upper bound on I is decreasing in integer y≥1 for these b: subtract 2 to obtain (b−2+128y)/(64y²+1), which has strictly negative derivative there. Thus once it falls below the smallest I, the enumeration stops permanently.

There are no negative terminals through m=23. There are exactly six thereafter within the stated range:

|m|I|terminal (x,y)|test that excludes all high-rung dyadic terms|
|--:|--:|:--|:--|
|25|43647|(12,1)|no zero mod 8|
|27|16511|(128,1)|zero mod 256 forces index 3 mod 6, hence zero mod 5|
|27|1535|(1027,2)|no zero mod 4|
|29|127|(1494,56)|no zero mod 16|
|31|10495|(267,12)|no zero mod 16|
|31|5695|(311,19)|no zero mod 2|

The actual recurrence has initial pair x,y and step w_(j+2)=I w_(j+1)−w_j−1. It is invertible at each modulus, so these cycles include both directions of the integer orbit. The exceptional m27 pair gives the two aligned rows
```
mod 256: 128 1 254 0 1 126
mod   5:   3 1   2 0 2   1
```
of period six. Its only mod-256 zero is therefore never dyadic. This excludes every n≥12 with just two aligned moduli, whereas checking the two coordinate images independently would not eliminate it. The other five listed tests already exclude n≥12. The 140 exact checks n=2 through 11 and m=5,7,…,31 are all coprime, computed by modular powering rather than constructing F_n.

Negative basins cannot be dismissed for the full Mersenne family: the terminal (12,1) repeats for every m=25+384k, k≥0. The divisor-side relation for fixed (x,y) is I=(b+64(x²+y²+x+y))/(1+64xy). Its integrality and I≡b mod64 persist when 2^m repeats modulo q=769, with 2^384=1 mod769. Increasing b increases I, and preserves x≤(Iy−1)/2, so the same x still is the smaller terminal root. This is a construction of genuine negative basins, not prime factors of F_n.

## Replay
```js
function orbit({I,x,y},p){const m=x=>(x%p+p)%p;let a=m(x),b=m(y),A=a,B=b,U=[];do{U.push(a);[a,b]=[b,m(I*b-a-1)];}while(a!==A||b!==B);return U;}
function gcd(a,b){return b?gcd(b,a%b):a;}
function pow(x,k,p){let r=1n;for(;k;k>>=1n,x=x*x%p)if(k&1n)r=r*x%p;return r;}
const guards=[8,256,4,16,16,2];let j=0;
for(let m=5;m<=31;m+=2){
 const b=2**m-1, Imin=b%64;
 let out=[];
 for(let y=1;;y++){
  const Imax=Math.floor((b+128*y*y+128*y)/(64*y*y+1));
  if(Imax<Imin)break;
  for(let I=Imin;I<=Imax&&I<b;I+=64){
   const h=(b-I)/64;
   if((I-2)*y*y-2*y>h)continue;
   const D=(I*y-1)**2-4*(y*y+y+h);
   if(!Number.isSafeInteger(D))throw Error("arithmetic bound");
   if(D<0)continue;
   let z=Math.floor(Math.sqrt(D));
   while((z+1)**2<=D)z++;
   while(z*z>D)z--;
   if(z*z===D&&(I*y-1-z)%2===0){
    const x=(I*y-1-z)/2;
    if(x>=y)out.push({m,I,h,x,y});
   }
  }
 }
 for(const u of out){
  const p=guards[j++],a=orbit(u,p);
  if(p!==256){if(a.includes(0))throw Error("dyadic phase");}
  else {
   const v=orbit(u,5);
   if(a.length!==6||v.length!==6||a.filter(x=>x===0).length!==1||a[3]||v[3])throw Error("synchronization");
  }
  console.log(u,p,a.length,a);
 }
 for(let n=2;n<=11;n++){
  const T=1n<<BigInt(n-1), D=T**4n+8n*T**3n+BigInt(b)*T*T-8n*T+1n;
  if(gcd(D,(1n+pow(2n,1n<<BigInt(n),D))%D)!==1n)throw Error("early rung");
 }
}
if(j!==6||pow(2n,384n,769n)!==1n)throw Error("terminal count or period");
```

Three further archive mechanisms: [reciprocal jet return](https://github.com/eliottcassidy2000/math/blob/545872587f2704da486c6d506f23bec6f5618545/01-canon/theorems/THM-3192-reciprocal-coefficient-jet-transfer-and-z-adic-pluecker-return.md) preserves the inhomogeneous recurrence state; [Berggren three-time parity support](https://github.com/eliottcassidy2000/math/blob/545872587f2704da486c6d506f23bec6f5618545/research/berggren-rank-one-parity-delay-three-time-support.md) distinguishes individual windows from simultaneous marked reads; [marked tournament carry form](https://github.com/eliottcassidy2000/math/blob/545872587f2704da486c6d506f23bec6f5618545/05-knowledge/results/marked_carry_hodge_reciprocity_second_moments_20261209.md) separates a congruence shadow from its integral certificate.
