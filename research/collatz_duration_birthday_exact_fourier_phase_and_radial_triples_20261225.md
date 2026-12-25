# Birthday duration graph: exact Fourier phase and negligible radial third-moment lane

For the reverse normalized highway permutation G(x)=−(9^x+7)/8 on Z_2, put q=M²=2^(2s), M=2^s, s≥4. The [flat-band theorem](https://github.com/eliottcassidy2000/math/commit/4f0facce90e16335a645c99cf87f3ea575f95f42) computed absolute Fourier coefficients. Here the entire odd-frequency phase is explicit, and a distinct spectral exceptional lane in the centered third moment can be removed.

## Eight-phase stationary packet

Write c=log(9)/8 in Z_2, c_x=(8G(x)+7)c. Let S(a,b)=sum_{x mod q} e_q(ax+bG(x)), e_q(t)=exp(2πit/q). Assume b odd. If a+3b is not zero mod8 then S=0. Otherwise there is a unique x0 in [0,M/8) satisfying a+b c_x0=0 mod M. Define
    A=(a+b c_x0)/M mod8,
    B=b c_x0 c mod16 (odd),
    T=a x0+b G(x0) mod q.
Then
    S(a,b)=2M (1+i^B) e_q(T) e_16(−A² B^(-1)).
The quotient A is read at sufficient precision; c_x0 mod q is enough. This expression preserves the named phase and agrees with the earlier magnitude sqrt(8q). The original forward permutation F is G(−x), so replace a by −a for F.

Proof: for x in [0,M), write every input x+iM. Taylor expansion of 9^(iM) gives G(x+iM)=G(x)+iM c_x mod q. Sum over i, retaining exactly the zeros of a+b c_x mod M with weight M. The map c_x runs once through its orbit of M/8 residues as x runs over [0,M/8), because v2(c_x−c_y)=3+v2(x−y). Its residue mod8 is 3. The eight solutions are x0+tM/8, 0≤t<8. Expand G at x0 to quadratic order: for H=tM/8, the j≥3 term c_x0 (log9)^(j−1) H^j/j! has valuation at least 2s for s≥4 (j=3 gives 3s−4; higher terms increase). Thus the phase difference modulo q is
    q/16 (2At+Bt²).
Completing the square modulo 16, a shift t→t+A/B permutes the eight terms since the quadratic exponential has period eight. The remaining sum over t=0,...,7 is 2(1+i^B), since squares mod16 occur as 0,1,4,9 twice each and the 1 and 9 phases cancel for odd B. This proves the formula.

For arbitrary b, reduce by its valuation using the flat-band theorem, with the odd-exponent quotient handled separately if needed. The formula above treats every odd b at the birthday modulus, not just short horizontal frequencies.

## Rational-ray third-moment contribution is O(log M/M)

Let N(X,Y) be the number of graph points in the cyclic M×M window with both origins uniform mod q. E N=1. Write the Fourier expansion of N−1 in the origin variables. Its nonzero coefficients have absolute values
    |C(a,b)|= q^(-2)|hat I(a)||hat I(b)||S(a,b)|
where I is the length-M interval. As usual use centered integer frequency representatives. The zero marginal modes vanish; every other nonzero coefficient has v2(a)=v2(b)=e and
    |S(a,b)|≤sqrt(8q 2^e).
Consequently for any primitive integer direction (u,v) with both coordinates nonzero, height D=max(|u|,|v|), and valid integer multiplier t≠0,
    |C(tu,tv)| ≤ C0/M · 2^(v2(t)/2) min(1,M/(D|t|)).
Here a nonzero coefficient forces u,v both odd (otherwise the valuations cannot agree); interval Fourier coefficients obey the elementary geometric-sum bound min(M,Cq/|a|).

The centered third moment is the sum of C(a1,b1)C(a2,b2)C(a3,b3) over frequency triples summing to zero mod q in both coordinates. Restrict to triples whose three centered vectors are **collinear over the rationals**, irrespective of their phase. Their total absolute contribution is O(log M/M), hence tends to zero. No cancellation assumption is needed.

Proof: all three nonzero vectors on one primitive ray are t_i(u,v). By Bezout, t1+t2+t3=0 mod q. Since each |t_i|≤q/(2D), at D≥2 this implies integer sum zero; at D=1 use the cyclic sum. Put T=M/D and w(t)=2^(v2(t)/2) min(1,T/|t|), w(0)=0. On Z, or the cyclic q group when D=1 using centered representatives, Young's convolution inequality gives
    sum_{t1+t2+t3=0} w(t1)w(t2)w(t3) ≤ (sum_t w(t)^(3/2))².
The valuation weight 2^(3v2(t)/4) has bounded mean over every interval [1,L]: split dyadic divisibility classes and sum O(L)·sum_{j≥0}2^(−j/4). By dyadic ranges in |t|, the weighted 3/2-norm sum is O(T) for T≥1, and O(T^(3/2)) for T<1 (the tail ∑2^(3v2(t)/4)|t|^(-3/2) is finite). Therefore a single ray costs at most C M^(-3) min(T²,T³) in the two respective regimes (use T² for T≥1 and T³ for T<1). There are O(D) primitive signed rays at height D. Summing D≤M gives O(log(2M)/M), and M<D≤q/2 gives O(1/M). This proves the assertion for all rationally collinear centered frequency vectors, including their permitted modular wraps.

This is a spectral counterpart of the [short physical Lambert lane](https://github.com/eliottcassidy2000/math/commit/dd4bcd0e7e423b15eea6a3516b587bff6693edc3) and the [repeated slope triple bound](https://github.com/eliottcassidy2000/each-problem/commit/f1b2034285ee8989416a080a3a99b5784246df3e), but the three notions of "direction" are not identical. Noncollinear integer frequencies whose determinants are divisible by q are not covered. The full distinct-slope long-span third moment would still need genuine cancellation, or a non-spectral counting argument; none of these claims proves Poisson or Collatz descent.

## Replay

The odd-frequency phase formula was numerically checked at s=4,5,6 on 900 frequency pairs each, maximum complex error <1.1e−12. The proof uses exact algebra, not these floating checks.
```js
function check(s){let q=2**(2*s),M=2**s,D=M/8,Q=BigInt(q);
let G=new Int32Array(q);G[0]=q-1;for(let x=1;x<q;x++)G[x]=(9*G[x-1]+7)%q;
function inv(a,m){let b=1n;while((a*b%m+m)%m!==1n)b+=2n;return b}
let c=0n;for(let j=1;j<=2*s+3;j++){let u=j,v=0;while(u%2===0){u/=2;v++}let e=3*(j-1)-v;if(e<2*s){let a=(1n<<BigInt(e))*inv(BigInt(u),Q);c=(c+(j%2?a:-a))%Q}}
c=(c+Q)%Q;let cnt=0,maxerr=0;
for(let b of [1,3,5,7,11,23])for(let a=0;a<Math.min(q,150);a++){
let S=[0,0];for(let x=0;x<q;x++){let t=2*Math.PI*((a*x+b*G[x])%q)/q;S[0]+=Math.cos(t);S[1]+=Math.sin(t)}
let z=-1,C=0n;for(let x=0;x<D;x++){let cc=((BigInt(8*G[x]+7)*c)%Q+Q)%Q;if((BigInt(a)+BigInt(b)*cc)%BigInt(M)===0n){z=x;C=cc;break}}
let P=[0,0];if(z>=0){let A=(BigInt(a)+BigInt(b)*C)/BigInt(M)%8n,B=BigInt(b)*C*c%16n,iB=inv(B,16n),phase=2*Math.PI*((a*z+b*G[z])%q)/q+2*Math.PI*Number((-A*A*iB)%16n)/16;let is=B%4n===1n?1:-1;P=[2*M*(Math.cos(phase)-is*Math.sin(phase)),2*M*(Math.sin(phase)+is*Math.cos(phase))]}
let err=Math.hypot(S[0]-P[0],S[1]-P[1]);maxerr=Math.max(maxerr,err);if(err>1e-6)throw Error("bad "+[s,a,b,z,err]);cnt++}
return {s,q,c:String(c),cnt,maxerr}}

for(let s=4;s<=6;s++)console.log(check(s));
```
Archive connections: [conductor-complete GRH decoder](https://github.com/eliottcassidy2000/math/commit/fd9b376048a83bd673419ffd535e0a1ad1fbcec8) retains the character phase, [primitive line bank](https://github.com/eliottcassidy2000/each-problem/commit/9ba53d351c496f92d421e7f9e83c57a860ba0040) separates conductor and integral lattice, and [exact Lambert coefficient](https://github.com/eliottcassidy2000/math/commit/dd4bcd0e7e423b15eea6a3516b587bff6693edc3) isolates a finite local dependence lane before estimating the whole.
