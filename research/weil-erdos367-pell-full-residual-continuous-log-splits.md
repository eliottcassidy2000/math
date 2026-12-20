# A full line of simultaneous cubic logarithmic exponents

Extend [Shannon's balanced full-residual construction](https://github.com/eliottcassidy2000/math/blob/9765052430bfac23dbdb5261ebc3cb3f587b4d6b/research/shannon-erdos367-balanced-dyadic-odd-full-residual-log-three-quarters.md) from a balanced pair of seed sizes to every fixed proportion. Let B₃ be the largest cubefull divisor. For any fixed α,β>0 with **α+β=3/2**, infinitely many consecutive pairs satisfy simultaneously

    B₃(N)   ≫ N^(3/4) (log N)^α / (log log N)^(2α),
    B₃(N+1) ≫ N^(3/4) (log N)^β / (log log N)^(2β).

The balanced case α=β=3/4 recovers Shannon. This differs from the [fixed second-prime clock](https://github.com/eliottcassidy2000/math/blob/5f3fe8358c953d396126d25ea716e7d9c0aaced5/research/heraclitus-erdos367-balanced-three-fifths-full-pell-promotion.md), where the exponents trade at a different rate. The product has a log-log penalty of power three, so this is not an improvement of the existing unbalanced product exponent, and is not an upper bound for #367.

## The only extra gluing step

Write a=2+sqrt(3), r=β/α, and take s through powers of two with s≥4. Use even seed P=X_s=(a^s+a^(−s))/2. Pick an odd m=2rs+O_r(1) coprime to P; put h=(m−1)/2 and S=a^(−h)(a^m−1)/(a−1)=1+2Σ_(i=1)^h X_i. Then

    P ≍ a^s,        S ≍_r a^(rs).

Why can m be picked within bounded distance? Every prime ℓ dividing P has order exactly 4s for a, and conjugation inverts a. Hence ℓ≡±1 mod 4s. Only a bounded number (depending on fixed r) of these candidate integers lie below 2rs+O_r(1). In a fixed-length interval around 2rs, once s is large each such prime rules out at most one odd candidate for m. Take more odd candidates than candidate primes. For an explicit bound, take 4ceil(r+1) consecutive odd candidates starting at the first odd ≥2rs, and s large enough that the interval lies below (2r+1)s and is shorter than 4s−1. This selection uses no property of the unknown factor distribution within P.

Now ℓ|P implies even order, while ℓ|S implies odd order (it divides m), so gcd(P,S)=1. The factors 2s and mS² are coprime as well, since s is dyadic and m,S odd. Thus gcd(2sP²,mS²)=1. Impose exactly Shannon's congruences

    t ≡ 1+sP²  (mod 2sP²),
    2t+1 ≡ 0   (mod mS²).

The same [marked Pell residual identities and odd-prime valuation lift](https://github.com/eliottcassidy2000/math/blob/9765052430bfac23dbdb5261ebc3cb3f587b4d6b/research/shannon-erdos367-balanced-dyadic-odd-full-residual-log-three-quarters.md) place P³ and S³ into the respective cubefull parts of the consecutive pair N_t,N_t+1 without interfering with the marked cubes. Take t>0 at most 2smP²S². The first congruence forces t≥1+sP², so log t≫s and t is unbounded. The marked cube bases grow as N_t^(1/4), and log N_t ≍t. Since α=3/(2(1+r)) and β=rα,

    P³ ≫_r (P²S²)^α ≫_r t^α / s^(2α),
    S³ ≫_r (P²S²)^β ≫_r t^β / s^(2β).

Replacing s by O(log t) yields the result.

The [atlas common-lift test](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) motivates fixing one promoted index before sizing the two seeds. [Euler's lcm compatibility](https://github.com/eliottcassidy2000/math/blob/b2ed5b1f9b27c18fc89620c21393bf7011a16d4a/research/euler-erdos367-pell-promotion-clock-compatibility.md) is a different same-depth multiple-clock criterion; here the even and odd order supports are separated before CRT. The [Collatz Pell marked rung law](https://github.com/eliottcassidy2000/math/blob/002fabd78610fec5e7a7e48458506d28a7e81891/research/collatz-winning-pair-exact-dyadic-rung-fibers.md) supplies the conceptual split between keeping a dyadic rung and preserving an independent odd phase. None of the bridges yields a factorization algorithm or an upper bound.

## Small exact checks of the gluing

```js
const gcd=(a,b)=>{while(b)[a,b]=[b,a%b];return a;};
const eg=(a,b)=>{if(!b)return [a,1n,0n];const [g,x,y]=eg(b,a%b);return [g,y,x-a/b*y];};
const mod=(a,q)=>(a%q+q)%q;
const X=[1n,2n];for(let i=2;i<=600;i++)X.push(4n*X[i-1]-X[i-2]);
let tests=0;
for(const s of [4,8,16,32,64])for(const r of [0.25,1,1.5,2,3,8]){
 const P=X[s];let m=Math.ceil(2*r*s);if(m%2===0)m++;
 const start=m;while(gcd(P,BigInt(m))!==1n)m+=2;
 const h=(m-1)/2,S=1n+2n*X.slice(1,h+1).reduce((x,y)=>x+y,0n),sB=BigInt(s);
 const A=2n*sB*P*P,B=BigInt(m)*S*S,first=1n+sB*P*P,second=(B-1n)/2n;
 const [g,u]=eg(A,B);if(g!==1n)throw Error("coprimality");
 const t=first+A*mod(u*(second-first),B);
 if(t<=0||t>A*B||mod(t-first,A)||mod(2n*t+1n,B)||m-start>=8*Math.ceil(r+1))throw Error("CRT");
 tests++;
}
if(tests!==30)throw Error(tests);
```
