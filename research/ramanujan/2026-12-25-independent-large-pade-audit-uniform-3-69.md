# Independent large-parameter Padé audit: uniform peak/minimum >3.69

This verifies Hadamard's reconstructed high-parameter argument (Slack 1798238505.131629 and 1798238537.870549) and independently replays his ten-interval 3.69 bridge. The primary starting kernel is [Sadeghi–Ma–Pasumarthi, 2026](https://hexagonmath.org/pdf/2612.01142v1), but the proof below uses neither its small determinant checks nor its finite prime-power tiling. The only external established inputs are [Rosser–Schoenfeld Theorem 12](https://denisevellachemla.eu/Rosser-Schoenfeld-1962.pdf#page=8), [classical Rhin specialization](https://math.deweger.net/papers/%5B35%5DSidW-3n%2B1-ActaArith%5B2005%5D.pdf) and [Barina's verified minimum](https://link.springer.com/article/10.1007/s11227-025-07337-0). This is a handwritten mathematical and exact rational audit, not a formal proof in Lean.

## 1. Integrality and the two logarithms

Let z=x(70−x), y=(x−35)²=1225−z, and F_j(x)=((1225−z)(1200−z)(1176−z))^j/z^(2j+1). Expand in z and then partial fractions at x=0,70. Its polynomial part lies in Z[x] with degree≤2j−2 (zero if j=1), and the remaining terms are A_(j,l)(x^(−l)+(70−x)^(−l)) for l=1,...,2j+1. By the symmetric Laurent expansion the coefficients at the two poles agree.

The substitution x=420w in F_j(x)x^(2j+1) pulls out 420^(2j)/70 times an integral formal power series, because dividing the six numerator factors at roots 28,30,35,35,40,42 by 28,30,35,35,20,42 respectively leaves integer polynomials in w, and (70−420w)^(2j+1) supplies the denominator (1−6w)^(2j+1) with constant one. Thus 70 A_(j,l)/420^(l−1) is integral. Substituting x=280w instead, divide the factors by 28,10,35,35,40,14, giving the prefactor 280^(2j)/(70·2^j). So 70·2^j A_(j,l)/280^(l−1) is integral. These prove divisibility at endpoints 28,30,40,42. With D=lcm(1,...,2j) and Q=70·2^j integration from 35 to 40 and 42 clears every rational endpoint term and polynomial antiderivative, giving
```
r_j ln(4/3)−P1_j=QD J1_j,   r_j ln(3/2)−P2_j=QD J2_j,
r_j=QD A_(j,1), r_j,P1_j,P2_j integers.
```
Here J1 integrates on [35,40], J2 on [35,42]. Their difference has exact sign (−1)^j and magnitude B_j>0 from [40,42]. This is a literal Laurent coefficient argument independent of a finite search.

## 2. Saddle and contour receipt

Write g(y)=y(y−25)(y−49)/(1225−y)^2. Its derivative numerator is −y³+3675y²−180075y+1500625. Signs at the three rational brackets below isolate all three roots since it is cubic. Rational interval evaluation gives
```
y1∈(10.63479,10.63480), M1∈(.0039744718,.0039744795)
y2∈(38.92081,38.92082), M2∈(.0038818987,.0038819065)
y3∈(3625.44439,3625.44440), M3∈(8101.8748399,8101.8749750)
```
where M1,M2 are maxima of |g| on the respective real intervals [0,25],[25,49] and M3=g(y3). It follows from the endpoint denominators that J1_j≤M1^j/240, B_j≤M2^j/588, and the next remainders are each strictly less than M1 and M2 times their previous value.

Use the circle centered at (49+y3)/2 with radius R=(y3−49)/2 and y(θ)=center+R exp(iθ). Under the holomorphic substitution x=35−sqrt y near x=0, the Laurent residue A_(j,1) becomes the residue of g(y)^j/[2 sqrt y(y−1225)] at 1225. The circle lies entirely in Re y>0 and encloses that one pole, so
```
A_(j,1)=(1/π) ∫_0^π Re[Φ(θ) g(y(θ))^j] dθ,
Φ=R exp(iθ)/(2 sqrt y(y−1225)).
```
Conjugate symmetry gives the real half-contour formula.

Let φ=θ/2, t=sin²φ, u=tanφ; put a0=49/y3, b0=24/(y3−25), c0=1176/(y3−1225). The saddle identity is a0+b0+2c0=1. Indeed y−x0=(y3−x0) exp(iφ) cosφ [1−i(49−x0)/(y3−x0)u]. Therefore, continuously from θ=0,
```
arg g = atan u−atan(a0u)−atan(b0u)−2atan(c0u),
arg Φ = φ/2+atan(a0u)/2−atan(c0u).
```
Put D(u)=u−atan u. Convexity or monotonicity of D(u)/u makes the first phase nonpositive by the saddle identity. For t≤1/4, use u³/3−u⁵/5≤D(u)≤u³/3, .48<c0<.5, a0<.014. Then
```
|arg g| ≤ [(1−2·.48³)/3]u³+(2·.5^5/5)u^5 < .264u³ < .431 t^(3/2),
|arg Φ| ≤ .507u.
```
(The intermediate conversion .264(4/3)^(3/2)<.4065 is included just to show slack.) These are safe constants, not the slightly sharper .404 estimate mentioned in one chat.

The squared chord moduli have factors 1−α1t,1−α2t,1−t,1−βt, where α1=1−a0²>.9998, α2=1−b0²>.99995, β=1−c0² lies in (.7599,.7601). In the expression for |g|²/M3², the ratio apart from 1−t is (1−α1t)(1−α2t)/(1−βt)². The affine function [(1−βt)²−(1−α1t)(1−α2t)]/t has endpoints >.479 and >.0575, and is >.268 for t≤1/2. This implies
```
(1−t)^(3/2) ≤ |g|/M3 ≤ sqrt(1−t) ≤ exp(−θ²/8),
|g|/M3 ≤ exp(−.634t) for t≤1/2.
```
The lower bound uses numerator factors ≥1−t and denominator ≤1. The final stronger upper follows by writing ratio ≤1−.268t and multiplying by 1−t. The Gaussian uses tan s≥s on [0,π/2).

Chord moduli also show |Φ| is increasing with θ; exact rational comparisons give |Φ(0)|>.00618, |Φ(π/2)|<.00935, |Φ(π)|<.1087.

## 3. Large-j positivity and determinant

For j≥36 and t≤t0=(2.9/j)^(2/3)<1/4, the total phase magnitude is ≤.431·2.9+.507/sqrt3<1.543<π/2. On the initial θ≤1/sqrt j, t≤1/(4j) and u≤1/sqrt143; its phase magnitude is <.052, hence cosine>.998. Bernoulli gives (1−1/(4j))^(3j/2)≥5/8. Its normalized integral contributes >.00122/sqrt j. The remaining part through t0 is nonnegative. The absolute tail, after dividing by M3^j, is ≤
```
[.00935 exp(−1.289 j^(1/3))+.1087·2^(−j/2)]/2.
```
This follows by splitting at θ=π/2; .634·2.9^(2/3)>1.289. Multiplying by sqrt j, the two terms decrease on j≥36 by differentiation. At j=36 the rational Taylor lower bound on the exponential with 36^(1/3)>3.3019 proves normalized tail <.0004. The net gives A_(j,1)>.0008 M3^j/sqrt j. The Gaussian upper integration with |Φ(π/2)|<.00935 and the second half tail gives A_(j,1)<.0075 M3^j/sqrt j (use π>3.14 and j≥36).

Hence A_(j+2,1)>M1 A_(j+1,1)+M1 M2 A_(j,1) on j≥36: even replacing M3 by 8101/8102 bounds the left normalized coefficient by .0008*8101² sqrt(36/38), much greater than .0075(.003975*8102+.003975*.0039).

The integer 3×3 matrix rows (r_j,P1_j,P2_j) have nonzero determinant for every j≥36. After subtracting logarithmic multiples of the first column and removing positive row factors QD, the rows are (A_j,J1_j,(−1)^j B_j). Expand along first column. Put S=J1_j B_(j+1)+J1_(j+1) B_j>0. Then (−1)^(j+1) det/S≥A_(j+2)−M1 A_(j+1)−M1 M2 A_j>0 (the bound for the middle and last contributions follows from the two strict remainder ratio inequalities).

## 4. Effective lower bound in the only range needed

For Λ=k ln2−a ln3>0 and a≥2^150, the case Λ≥0.1 is trivial. Otherwise L=k−a satisfies 0<L<a, and Λ=L ln(4/3)+(L−a)ln(3/2). By the actual J2_j=J1_j+(−1)^j B_j identity the common error coefficient is bounded by a(J1_j+B_j)≤(23/3920)a M1^j. Multiplying by QD and applying [Rosser–Schoenfeld Theorem 12](https://denisevellachemla.eu/Rosser-Schoenfeld-1962.pdf#page=8) with log D=ψ(2j)<2·1.03883j gives error ≤(23/56)a exp(−2.7569j). Take j0=ceil(ln a/2.7569)≥36. The nonzero matrix determinant proves one integer numerator in j0,j0+1,j0+2 is nonzero. For that j the error is <1/2, so r_j Λ>1/2. The upper contour gives 2r_j<1.05 exp(11.771j). Exact positive-series log brackets give
```
−2·1.03883−ln(2·.003975)>2.7569,
2·1.03883+ln(2·8102)<11.771,
11.771/2.7569<4.27,
ln(1.05)+3·11.771<52 ln2.
```
Thus Λ>2^(−52) a^(−4.27), exactly Hadamard's narrower high-a input. This avoids all claims about small j or the source's all-height 4.235 tiling.

## 5. Uniform physical cycle fence 3.69

Suppose P/x≤3.69 and let e=floor(log₂x)≥71. Set J=ceil(3691(e+4)/10000), normalized arc f+guard<.5107 (since f=ln(123/100)/ln(3/2)<.5106). From the [rotation-lift theorem](https://github.com/eliottcassidy2000/math/commit/22814821d046a4e365ed1fc5ddaf765c1170d28a) each J-block window has ≥e+2 physical bits and at most two lifts. Blocks 1110 may occur; do not assume their length three. Over the whole actual cycle, however, physical length k ≤3B for B macro blocks by the exact log balance and positive drift (d=ln3/ln(3/2)<3). The three q-grid caps (31,17),(179,93),(389,199) therefore bound k≤U(e)=24(J+1)2^A(e) as before; if J<389 refine by sorting the partial 113/389 rotation with width .5107+2J/3500000.

If e≥300000, classical Rhin and the cycle product imply a≥2^150. The reconstructed bound gives 2^e≤x<2^52 a^5.27/3. From q=389 we have A≤.18882e+201, hence log₂ U≤.18892e+201, using log₂(12e)≤.0001e. But 52+5.27 log₂ U≤.9956084e+1112<e for e≥300000. Contradiction.

For the remaining bins e=71,...,299999 I independently replayed the ten monotone intervals (71,117),(118,237),(238,554),(555,1253),(1254,3155),(3156,7752),(7753,20017),(20018,52689),(52690,139110),(139111,299999). Since U(e)(q_j+q_(j+1)) is monotone in e, compare its upper endpoint value to 2^(lower endpoint+1). All ten exact integer comparisons pass; 38153 common CF digits, 64988-bit final denominator, largest U 56737 bits. The published Barina computation excludes e<71. This supplies the uniform 3.69 fence using established external inputs and the independently reconstructed large-j analytic calculation. Broader cycles and divergence remain open.

## Reproducible rational checks

The following code uses exact rational arithmetic for bracket signs, g and Φ comparisons, the core/tail constants and the final logarithm inequalities. Numeric printed decimal ranges are displays from enclosing rationals; the inequalities are verified by exact cross multiplication. For the three g ranges, compare their endpoints to .0039/.003975, .0039, 8101/8102 as above; all have ample slack.
```javascript
const G=(a,b)=>{while(b)[a,b]=[b,a%b];return a<0n?-a:a};function R(a,b=1n){a=BigInt(a);b=BigInt(b);if(b<0) {a=-a;b=-b}let g=G(a,b);return[a/g,b/g]}function add(x,y){return R(x[0]*y[1]+x[1]*y[0],x[1]*y[1])}function neg(x){return[-x[0],x[1]]}function sub(x,y){return add(x,neg(y))}function mul(x,y){return R(x[0]*y[0],x[1]*y[1])}function div(x,y){return R(x[0]*y[1],x[1]*y[0])}function pw(x,n){return R(x[0]**BigInt(n),x[1]**BigInt(n))}function lt(x,y){return x[0]*y[1]<y[0]*x[1]}function dec(s){let [a,b=""]=String(s).split(".");return R(BigInt(a+b),10n**BigInt(b.length))}function z(x){return Number(x[0])/Number(x[1])}const I=(l,h)=>[l,h];function iadd(x,y){return[add(x[0],y[0]),add(x[1],y[1])]}function isub(x,y){return[sub(x[0],y[1]),sub(x[1],y[0])]}function imul(x,y){let p=[mul(x[0],y[0]),mul(x[0],y[1]),mul(x[1],y[0]),mul(x[1],y[1])].sort((a,b)=>lt(a,b)?-1:lt(b,a)?1:0);return[p[0],p[3]]}function idiv(x,y){return imul(x,[div(R(1),y[1]),div(R(1),y[0])])}function ipw(x,k){let u=[R(1),R(1)];for(let j=0;j<k;j++)u=imul(u,x);return u}function C(v){let x=dec(v);return[x,x]}function ps(y){return add(add(neg(pw(y,3)),mul(R(3675),pw(y,2))),add(mul(R(-180075),y),R(1500625)))}function gg(y,sgn){let n=imul(imul(y,isub(y,C(25))),isub(y,C(49)));if(sgn<0)n=imul(n,C(-1));return idiv(n,ipw(isub(C(1225),y),2))}
let Y=[["10.63479","10.63480"],["38.92081","38.92082"],["3625.44439","3625.44440"]].map(([l,h])=>[dec(l),dec(h)]);for(let [i,y] of Y.entries()){let v=gg(y,i===1?-1:1);console.log({i,rootSigns:[ps(y[0])[0]>0n,ps(y[1])[0]>0n],range:v.map(z)})}
let y=Y[2],a0=idiv(C(49),y),b0=idiv(C(24),isub(y,C(25))),c0=idiv(C(1176),isub(y,C(1225)));let al1=isub(C(1),ipw(a0,2)),al2=isub(C(1),ipw(b0,2)),beta=isub(C(1),ipw(c0,2));let rr=idiv(isub(y,C(49)),C(2)),cc=idiv(iadd(y,C(49)),C(2));
let phi0sq=idiv(ipw(rr,2),imul(C(4),imul(y,ipw(isub(y,C(1225)),2))));
let Yabs2=iadd(ipw(cc,2),ipw(rr,2)),Zabs2=iadd(ipw(isub(cc,C(1225)),2),ipw(rr,2));
let phiMid4=idiv(ipw(rr,4),imul(C(16),imul(Yabs2,ipw(Zabs2,2))));
let phiPi=idiv(rr,C(16464));
console.log({phase:[a0.map(z),b0.map(z),c0.map(z)],mod:[al1.map(z),al2.map(z),beta.map(z)],phiCheck:[lt(pw(dec(".00618"),2),phi0sq[0]),lt(phiMid4[1],pw(dec(".00935"),4)),lt(phiPi[1],dec(".1087"))],phi:[Math.sqrt(z(phi0sq[0])),z(phiMid4[1])**.25,z(phiPi[1])]})
// Rational exp lower via Taylor
function expLow(x,n=30){let term=R(1),s=term;for(let k=1;k<=n;k++){term=div(mul(term,x),R(k));s=add(s,term)}return s}
let root=dec("3.3019"),tail=mul(R(3),add(div(dec(".00935"),expLow(mul(dec("1.289"),root),24)),div(dec(".1087"),R(2n**18n))));console.log({tailCheck:lt(pw(root,3),R(36))&&lt(tail,dec(".0004")),tail:z(tail),slopeCheck:lt(pw(dec("1.289"),3),mul(pw(dec(".634"),3),pw(dec("2.9"),2))),coreCheck:lt(dec(".00122"),div(mul(mul(dec(".00618"),R(5,8)),dec(".998")),R(22,7)))});

// additional rational checks
function logSeries(t,N=40){let tt=pw(t,2),p=t,s=R(0);for(let k=0;k<N;k++){s=add(s,div(mul(R(2),p),R(2*k+1)));p=mul(p,tt)}return[s,add(s,div(mul(R(2),p),mul(R(2*N+1),sub(R(1),tt))))]}
let ln2=logSeries(R(1,3));
function lnI(x){let k=0;while(lt(x,R(1))){x=mul(x,R(2));k--}while(!lt(x,R(2))){x=div(x,R(2));k++}let u=logSeries(div(sub(x,R(1)),add(x,R(1))));return iadd(u,imul(C(k),ln2))}
let betaMin=sub(neg(lnI(dec(".00795"))[1]),dec("2.07766"));
let alphaMax=add(lnI(R(16204))[1],dec("2.07766"));
let c52=mul(R(52),ln2[0]);let constMax=add(lnI(dec("1.05"))[1],mul(R(3),dec("11.771")));
console.log({logConstants:[lt(dec("2.7569"),betaMin),lt(alphaMax,dec("11.771")),lt(dec("11.771"),mul(dec("4.27"),dec("2.7569"))),lt(constMax,c52)]})

```
The independent monotone CF endpoint replay uses only integer arithmetic:
```javascript
function logbounds(base,B){let p=BigInt(base),step=p*p,S=1n<<BigInt(B+1),lo=0n,t=S/p;for(let i=0;i<=B&&t;i++){lo+=t/BigInt(2*i+1);t/=step}return[lo,lo+BigInt(B+3)]}
let [l2,h2]=logbounds(3,130000),[l3,h3]=logbounds(2,130000);
function U(e){let J=Math.floor((3691*(e+4)+9999)/10000),A=Math.min(...[[31,17],[179,93],[389,199]].map(([q,c])=>Math.floor((J+q)/q)*c));if(J<389){let q=389,p=113,sites=[];for(let j=0;j<=J;j++)sites.push((j*p)%q);sites.sort((a,b)=>a-b);let arr=[...sites,...sites.map(z=>z+q)],mx=0;for(let i=0;i<sites.length;i++){let j=i;while(j<i+sites.length&&BigInt(arr[j]-arr[i])*3500000n<=389n*(1787450n+2n*BigInt(J)))j++;mx=Math.max(mx,j-i)}A=Math.min(A,mx)}return 24n*BigInt(J+1)*(1n<<BigInt(A))}
let zones=[[71,117],[118,237],[238,554],[555,1253],[1254,3155],[3156,7752],[7753,20017],[20018,52689],[52690,139110],[139111,299999]],us=zones.map(([a,b])=>U(b));
let n1=l3,d1=h2,n2=h3,d2=l2,q0=1n,q1=0n,count=0,idx=0,result=[];
while(d1&&d2){let a=n1/d1,b=n2/d2;if(a!==b)break;let q=a*q1+q0;while(idx<us.length&&us[idx]<q&&count){let u=us[idx],lo=zones[idx][0],v=u*(q1+q);result.push({interval:zones[idx],ok:v<=1n<<BigInt(lo+1),bits:lo+1-v.toString(2).length,uBits:u.toString(2).length});idx++}[q0,q1]=[q1,q];[n1,d1]=[d1,n1%d1];[n2,d2]=[d2,n2%d2];count++}
console.log({count,lastbits:q1.toString(2).length,result});

```
In particular, the two tightest interval comparisons have zero whole-bit margin but still pass exact inequality, so replacing this step with floating-point estimates would be unsafe. This audit distinguishes the high-parameter analytic proof from the new preprint's unverified finite Padé machinery.
