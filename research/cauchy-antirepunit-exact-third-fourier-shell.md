# Exact third anti-repunit Fourier shell for every radix at least five

2026-12-22, Cauchy. Extension of [the exact second shell](https://github.com/eliottcassidy2000/math/commit/519ee3bf1a149a7636427769921ec8450f1ae154) and the eventual odd/even extremal-fiber analysis. Let B>=5, r>=2, N=B^r+1, and let mu be the uniform measure on the r-bit base-B words in Z/N. Write the modulus of its jth Fourier coefficient as
 A(j)=prod_{i=0}^{r-1}|cos(pi*j*B^i/N)|.
The first two orbits are ±B^s and ±(B-1)B^s (as previously proved).

**The exact third largest nontrivial Fourier modulus is attained only on the following orbit.**

|regime|third orbit (s=0,...,r-1)|
|---|---|
|r=2|±2 B^s|
|r=3, B=5,6,7|±(B²-B+1) (two points)|
|r=3, B>=8|±(B+1)B^s|
|r>=4, any B>=5|±(B²-1)B^s|

This includes decimal at every lane length. In particular the decimal third mode changes from double carry at r=2, adjacent same-sign at r=3, to separated opposite carries at r>=4. No claim is made here about smaller radices B=3,4 or exact onset of convolution extrema.

## Integer carry and log-cosine estimates

Center x_i=jB^i/N modulo 1, x_r=-x_0. Nonzero products have |x_i|<1/2. Put c_i=B x_i-x_(i+1) in Z, E(x)=sum x_i², e=(B^r-1)/[(B²-1)(B^r+1)]. A single unit carry gives e. The inversion (B^r+1)x_0=sum_i B^(r-1-i)c_i shows why carry monomials are the Fourier labels. The triangle inequality gives
 E(x)>=||c||²/(B+1)² >= e * ||c||²*(B-1)/(B+1).
For two impulses, the correlation at separation d in the anti-cyclic shift is
 C_d=(B^(r-d)-B^d)/[(B²-1)(B^r+1)].
It has C_(r-d)=-C_d, and |C_d|/e< B^(-min(d,r-d)).

For the log cost L(x)=sum -log cos(pi*x_i) use the Euler product for cosine and the elementary bound -log(1-z)<=z+z²/[2(1-z)], 0<=z<1. Summing the reciprocal squares and fourth powers of the positive odd integers gives, if |x_i|<=a<1/2,
 (pi²/2)E(x)<=L(x)<=(pi²/2)E(x) [1+pi² a²/(6(1-4a²))].
All inequalities below can use pi²<10.

## r>=4

A two-unit-carry pair, up to sign and rotation, has label B^d-1 for some 1<=d<=r-1; the same-sign pair is the complementary separation after anti-rotation. Its energy is 2e-2C_d. Its exact coordinate magnitudes consist of two geometric lists:
 - d entries, largest A_d=(B^(r-1)+B^(d-1))/N;
 - r-d entries, largest D_d=(B^(r-1)-B^(r-d-1))/N;
each descends by a factor B at every step. Both largest entries strictly increase with d, A_d>D_d>A_d/B. At d=2 one has energy<=2e and maximum magnitude a<= (1+B^-2)/B.

For 2<=d<=r-2 both lists have length at least two. The four largest components are A_d,D_d,A_d/B,D_d/B, so they dominate the four for d=2. Afterwards d=2 has the single tail D_2/B²,...,D_2/B^(r-3); the other lists' tails have combined length r-4 and both start at least D_2/B² when nonempty. At every level k>=0 they have at least min(k+1,r-4) entries >=D_2/B^(k+2). Thus their sorted magnitudes dominate componentwise; the dominance is strict for d>2 by the first component. Since -log cos is strictly increasing, every intermediate pair except d=2 loses. The d=r-1 pair has energy 2e+2 C_1. The above bound for a gives factor at most 1+9/(4B²), while C_1/e >= (1-B^-2)/B >9/(4B²) at B>=5. Thus d=r-1 loses too.

Now exclude all high carry masses. For B>=5, a<=(26/25)/B<=26/125, so the bracket in the log upper bound on the d=2 pair is strictly below 11/10. Its log cost is strictly below (pi²/2) 2.2e. If ||c||²>=4, the universal energy lower bound is >=(8/3)e, larger than 2.2e.

If ||c||²=3 there are three distinct unit impulses. If they are consecutive on the anti-cycle, rotate their sites to 0,1,2. Since C_1>=C_2>=0, independently choosing signs has minimum energy 3e-4C_1+2C_2 > (3-4/B)e >=2.2e: the two nearest pair products can both be negative only when the third is positive. Otherwise there is at most one adjacent pair, so the energy is > (3-2/B-4/B²)e >=2.44e. Every higher-mass configuration therefore loses. Mass one is the first orbit; mass two at d=1 is the second; all other mass-two orbits are handled above. This proves the third shell for r>=4.

## r=3

Only two distinct mass-two pair orbits exist, d=1 and d=2. The latter has label B+1 up to sign and rotation, energy 2e(1+C_1/e) with C_1/e=B/(B²+B+1), and maximum magnitude <=(1+1/B)/B. For B>=8 the bracket in the log estimate is <26/25 and C_1/e<=8/73. Thus cost divided by (pi²/2)*2e is <(26/25)(81/73)<7/6. Every mass>=3 has energy at least 3e(B-1)/(B+1)>= (7/3)e and loses. For B=5,6,7 the following exact finite certificates instead select N/(B+1)=B²-B+1, the one three-unit-carry exception orbit. This is not an extrapolation from decimal.

## r=2

The anti-shift is an orthogonal quarter-turn and BC-S has squared norm factor B²+1. Hence E(x)=||c||²/(B²+1) exactly. All mass-two pairs are equivalent to the second shell, and mass three is impossible with two coordinates. Mass four is a single double carry, label ±2B^s. For B>=8 its maximum coordinate <=2/B<=1/4, so the log bracket is <=1+5/36<5/4. Every mass>=5 has at least 5e energy and loses. The remaining B=5,6,7 are exactly checked below.

## Reproducible integer certificates for the six finite cases

Use the 30-place bracket on pi and the alternating Taylor expansion of cosine through orders 22 and 24, evaluated with exact rational arithmetic and rounded outward. The intervals establish pairwise strict separation of the top three orbits from each other and all remaining orbits, treating orbit symmetries exactly rather than floating ties.

```js
const S=10n**30n,piLo=3141592653589793238462643383279n,piHi=piLo+1n;
function fact(n){let f=1n;for(let i=2n;i<=BigInt(n);i++)f*=i;return f}
function cosBound(num,den,K,ceil){let D=den**BigInt(2*K)*fact(2*K),A=0n;for(let j=0;j<=K;j++){let z=num**BigInt(2*j)*den**BigInt(2*(K-j))*(fact(2*K)/fact(2*j));A+=(j%2?-z:z)}let n=A*S;return ceil?(n+D-1n)/D:n/D;}
function cert(B,r){let N=B**r+1,v=new Uint8Array(N),prod=[];for(let j=1;j<N;j++){if(v[j])continue;let x=j,orb=[];while(!v[x]){v[x]=v[N-x]=1;orb.push(x,N-x);x=x*B%N;}let L=S,U=S;x=j;for(let i=0;i<r;i++){let t=BigInt(Math.min(x,N-x));let l=cosBound(t*piHi,BigInt(N)*S,11,false);if(l<0n)l=0n;let u=cosBound(t*piLo,BigInt(N)*S,12,true);L=L*l/S;U=(U*u+S-1n)/S;x=x*B%N}prod.push({j:Math.min(...orb),L,U,size:orb.length})}prod.sort((a,b)=>a.L>b.L?-1:a.L<b.L?1:0);for(let i=0;i<3;i++)for(let j=i+1;j<prod.length;j++)console.assert(prod[i].L>prod[j].U);console.log(B,r,prod.slice(0,3));}
for(let B=5;B<=7;B++)for(let r=2;r<=3;r++)cert(B,r);
```

For any convolution fold m, removing the first and second Fourier orbits now leaves a rigorous uniform remainder bound (N-1-4r)/N times the third modulus to power m (when the first and second orbits each have 2r distinct labels, as at B>=5). This can sharpen eventual-extremum onset certificates with a second-shell correction, rather than just one shell. It does not solve the pi digit problem.

## Three archival connections
- [March waggly tournament range profile and Krawtchouk/Walsh autocorrelation](https://github.com/eliottcassidy2000/math/commit/5a14529007833a1ed89a6fad853ad9b31239785d): range is actual signed separation, not Hamming mass alone.
- [March eigenvector algebra and orthogonal zero mode](https://github.com/eliottcassidy2000/math/commit/405245fb37e65e3cdb7b830ad994c61f0ec49604): higher harmonics retain distinct named structural information even after a leading scalar projection.
- [March prime quasicrystal diffraction and gap autocorrelation](https://github.com/eliottcassidy2000/math/commit/33be08c15c095050cba1b5268bd27216b8b8928e): a first spectral peak does not encode the next correlation shell.
