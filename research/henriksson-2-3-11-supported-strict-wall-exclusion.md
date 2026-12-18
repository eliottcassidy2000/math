# The strict root-18 wall on every {2,3,11}-supported scale

**Result.** In the [named 3–4–5 square-sum repair](https://github.com/eliottcassidy2000/math/blob/e86172b582be94705efa162ef26165b6c98fbc47/research/henriksson-square-sum-345-prime-power-and-mixed-scale-law.md), no {2,3,11}-supported scale gives a bridge *both* strictly below 20g² and strictly below 18g²+12g+1. Equivalently the first bridge B(g) is strictly below the root-18 wall exactly at g=1,2,3,4,6 in this semigroup, always by the old baseline. This complements [Erdős's equality classification](https://github.com/eliottcassidy2000/math/blob/4d80a414e85c65578ee03e2f0b247b51a99324a4/research/henriksson-root18-wall-exact-2-3-11-supported-contacts.md) and replaces the [ineffective finite tail of the bounded scan](https://github.com/eliottcassidy2000/math/blob/deca99365ec0d6038d50f97bf606dc1a7e888d06/research/littlewood-square-sum-two-three-smooth-logarithmic-fence.md) by an explicit all-scale exclusion. In particular the prime scale 11 gives equality on the label-5 route, not a strict improvement through the wall.

## First cutoff: a linear form in four logs

Keep a route x∈{4,5,11,12}, r∈{16,18}. Let d=r−x, t=(v−u)/g=P/Q in lowest terms, α=√(18+r)−√(18+x). For a bridge with 18<w/g²≤20 we have 1/3<t<4/3 and t<α. The primitive scale is PQ/gcd(P,d), doubled exactly when the resulting two root factors have different parities; all realizations are its multiples. By PQ balancing, if the scale is supported on 2,3,11 then t=z·2^i3^j11^ell with z a divisor of the prime-to-{2,3,11} part of d. Across the routes there are twelve (x,r,z) cases.

Write F(t)=((d/t−t)/2)²−(18+x). On [t,α], −F′>4, and α>1/3. On the strictly winning side F(t)<13/g, hence 0<1−t/α<10/g. The linear form t/α−1 does not vanish because α is irrational. Apply the explicit real-field version of [Matveev's bound](https://www.mathnet.ru/php/archive.phtml?jrnid=im&option_lang=eng&paperid=314&wshow=paper), with up to four numbers 2,3,11,z/α in degree at most 4, and height allowances 3,5,10,30. Indeed α is an algebraic integer with conjugates of magnitude <12, z≤14, and h(z/α)≤log 14+log 12. The usual coefficient 1.4·30^(t+3)·t^4.5·D²(1+log D) times those allowances is <10^19; skip zero exponents. Thus |1−t/α|> exp(−10^19(1+log H)) for H=max(1,|i|,|j|,|ell|). Since P<4g/3 and Q≤g, H≤2log g+2. At H≥10^23 the two bounds contradict (H−2)/2>log 10+10^19(1+log H), whose difference is already positive and increasing there. So H<10^23.

## Second cutoff: one simultaneous modular read

There is one denominator q that resolves all twelve offsets at once. Define ρ=log₂3, σ=log₂11, θ=log₂(α/z). The following checkable integer certificate gives
     
    q = 599106557491826792321326493836350442405245856422804843,
    ||qρ||+||qσ|| < 10^(-27),       min ||qθ|| > 11/100.

Here ||·|| denotes distance to the nearest integer. For g≥20, |i+jρ+ell σ−θ|<30/g by the previous inequality on t/α. Multiply by q. The two large exponents together cost at most 10^23·10^(-27) on the circle, while the offset is more than 11/100 away from an integer. Thus 30q/g>1/100, so g<3000q<2^192. The proof of the cutoff uses only the verified inequalities for q, not the lattice reduction used to find it.

The following fixed-point check uses no floating-point transcendental values. Square roots are floored integer square roots at scale T. For logs normalize the argument to [1,2] and use 2·atanh((x−1)/(x+1)); the last term is degree 399. The exact normalized |z|≤1/3 gives tail <10^(-190); all truncations in the 200-term recurrence and the range reduction contribute <10^6/T to each logarithm. For example the recurring power error is bounded by a geometric recurrence of ratio ≤1/9 with additive error <5/T, and the 200 divisions add <200/T. The smallest original argument α/z exceeds 1/42, so the initial square-root and division errors multiply by at most 64 on normalization. The ratio to log 2 is consequently accurate to <10^7/T, the explicitly paid margin.

```js
const T=10n**140n,q=599106557491826792321326493836350442405245856422804843n;
const abs=x=>x<0n?-x:x;
function sqrt(n){let a=1n<<BigInt(Math.ceil(n.toString(2).length/2)),b=(a+n/a)>>1n;while(b<a){a=b;b=(a+n/a)>>1n;}return a;}
function core(x){const z=(x-T)*T/(x+T),z2=z*z/T;let h=0n,v=z;for(let j=1n;j<=399n;j+=2n){h+=v/j;v=v*z2/T;}return 2n*h;}
const L=core(2n*T);
function log(x){let s=0n;while(x<T){s--;x*=2n;}while(x>2n*T){s++;x/=2n;}return core(x)+s*L;}
const norm=x=>{x=abs(x)%T;return x<T-x?x:T-x};
const rho=log(3n*T)*T/L,sigma=log(11n*T)*T/L;
if(norm(q*rho)+norm(q*sigma)+2n*q*10n**7n>=T/10n**27n)throw Error("clock");
let cells=0;
for(const x of [4n,5n,11n,12n])for(const r of [16n,18n]){
 let d=r-x;for(const p of [2n,3n,11n])while(d%p===0n)d/=p;
 const alpha=sqrt((18n+r)*T*T)-sqrt((18n+x)*T*T);
 for(let z=1n;z<=d;z++)if(d%z===0n){
  const theta=log(alpha/z)*T/L;
  if(norm(q*theta)-q*10n**7n<=11n*T/100n)throw Error("offset");
  cells++;
 }
}
if(cells!==12||3000n*q>=2n**192n)throw Error("cutoff");
```

## Final integer scan

Under that cutoff, |i|≤193, |j|≤122, |ell|≤56 suffice from P<4g/3,Q≤g. At fixed i,j,z, there is at most one ell putting t in (1/3,4/3) since 11>4, found by exact binary search. We use only primitive scales. Multiplying a primitive scale never improves the wall test, since the normalized wall decreases. The scan gives 2,814 early primitive route-ratios and only the scale-one baseline w=20 on the strictly winning side. Its multiples beat the wall iff 2g²<12g+1, so the supported scales are exactly 1,2,3,4,6.
     
```js
const G=1n<<192n;const Z=Array.from({length:194},(_,i)=>2n**BigInt(i)),Y=Array.from({length:123},(_,i)=>3n**BigInt(i)),J=Array.from({length:57},(_,i)=>11n**BigInt(i));const gcd=(a,b)=>{while(b)[a,b]=[b,a%b];return a};let out=[],early=0;
for(const x of [4n,5n,11n,12n])for(const r of [16n,18n]){
 let D=r-x,tail=D;for(const p of [2n,3n,11n])while(tail%p===0n)tail/=p;
 for(let z=1n;z<=tail;z++)if(tail%z===0n)
 for(let i=-193;i<=193;i++)for(let j=-122;j<=122;j++){
  let N=z*Z[Math.max(i,0)]*Y[Math.max(j,0)],Q=Z[Math.max(-i,0)]*Y[Math.max(-j,0)];if(N>2n*G||Q>G)continue;
  let l=-56,u=57;
  while(l<u){const m=(l+u)>>1;
   const yes=m>=0?3n*N*J[m]>Q:3n*N>Q*J[-m];
   if(yes)u=m;else l=m+1;
  }
  if(l>56)continue;
  const P=N*J[Math.max(l,0)],B=Q*J[Math.max(-l,0)];if(3n*P>=4n*B)continue;
  const c=gcd(P,D),a=P*P/c,b=D*B*B/c,f=1n+(a+b)%2n,g=f*P*B/c;if(g>=G||b<=a)continue;
  const v=f*(b+a)/2n,u0=f*(b-a)/2n,K=u0*u0-(18n+x)*g*g;if(K<=0n||K>2n*g*g)continue;
  early++;if(K<12n*g+1n)out.push([g,x,r,K,u0,v,i,j,l,z]);
 }
}
if(early!==2814||out.length!==1||String(out[0])!=="1,5,16,2,5,6,0,0,0,1")throw Error("scan");

```

The [half-Pell step](https://github.com/eliottcassidy2000/math/blob/4d80a414e85c65578ee03e2f0b247b51a99324a4/research/henriksson-root18-wall-exact-2-3-11-supported-contacts.md) keeps the support of the integer scale explicit; the [prime-packet bank](https://github.com/eliottcassidy2000/math/blob/98837c7b559ae71d0c91fef623c56ae29aaf3d7e) motivates separating simultaneous constraints from independent per-prime passes; and the [signed registration of two clocks](https://github.com/eliottcassidy2000/math/blob/052c2d01656f5d3c19b90cb197f4b36b501d227a/research/absolute-shtuka-two-frobenius-clocks-closed-section-obstruction.md) distinguishes two periodic coordinates from a single integer read that nearly returns both. Here that single read is an exact Diophantine certificate. This is for the eight named square-sum routes, not the unrestricted graph or a Selberg zero theorem.
