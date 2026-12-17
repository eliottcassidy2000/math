# Exact reflection fibers of the linked Pell square-shadow

The [compressed square clock](https://github.com/eliottcassidy2000/math/blob/b8301fc0b1ea37c3fb5c36b5f25172a3adc6230e/research/collatz-84-square-shadow-exact-period-and-linked-bank-compression.md) keeps the true period m=ord(V) of y_e², with S=1+√6 and V=(5+2√6)². There is a further quotient for computing the **value** of each local read. This quotient is not another period and must not be substituted into a CRT gcd.

For p≥7 put W=Sbar²/S²=(73−28√6)/25. If W is not in <V> mod p, all m square values are distinct. Otherwise let c be its unique logarithm in Z/m. Then the complete fibers of e↦y_e² mod p are the orbits of
```
e ↦ c−e mod m.
```
If an allowed linked phase is e≡r mod d, d=gcd(m,M), an orbit can use that phase iff one of its **actual** exponents equals r mod d. In particular a single phase is internally stable under reflection iff 2r≡c mod d; in a nonstable phase the distinct-value count remains m/d. Keep all phase tags, or restore both reflected exponents before the final linked test.

## Exact collision identity, including higher digits

Write Z_e=S²V^e, so 24y_e²=Z_e+25/Z_e+10. Subtraction gives
```
24(y_i²−y_j²) = (Z_i−Z_j)(1−25/(Z_i Z_j)).
```
For p≥7 all fixed denominators are units. In the nonsplit unramified quadratic algebra, reduction gives a field, so equal values force V^i=V^j or V^(i+j)=W. In the split algebra, equality in either coordinate gives the same alternatives in the other, since the elements being compared are norm-one and the other coordinate is the inverse. Over the p-adic algebra the sharper valuation law is
```
v_p(y_i²−y_j²) = v_p(V^(i−j)−1) + v_p(V^(i+j)−W).
```
Evaluate in the unramified quadratic field or one chosen split coordinate; both terms have the same valuation in the other split coordinate if it is used. Thus modulo p^a, two individually nonidentical reads can alias when the two valuation contributions together reach a. The mod-p reflection alone is not the p^a fiber theorem.

## Checked bank count

Across the primes 7–30,000, 2,327 of 3,242 clocks have a reflection. The 16,278,812 mod-p clock slots there use just **8,874,629 distinct numeric reads**. Including p=5 adds two distinct reads (one exponential survives). Prime 13121, used as a terminal veto in the [width-84 certificate](https://github.com/eliottcassidy2000/math/blob/ae4227277fa7582e6ea14ce6de24b3dcdb4bf306/research/heraclitus_collatz_third_square_join_exclusion_84_whole_initial_ascent.md), has m=6561 and reflection c=1021, yielding 3,281 numeric reads with one fixed point. By contrast 163 has m=27 and no reflection, so all 27 values remain. This prices a full-bank value cache, not early stopping or a new inverse-length exclusion.

The [common suffix atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/phase-keys-and-common-suffix-masks.md) distinguishes a retained shared phase from a coarse value key. Here the rank-one trace supplies a second involution, while the prime-power valuation shows exactly which pair of address errors can combine. This is an equivalent local verifier only when the original exponent labels remain available.

~~~js

const N=30000,P=new Uint8Array(N+1);P.fill(1,2);
for(let i=2;i*i<=N;i++)if(P[i])for(let j=i*i;j<=N;j+=i)P[j]=0;
const mod=(a,p)=>(a%p+p)%p;
function pow(a,k,p){let z=1;for(;k;k>>=1,a=a*a%p)if(k&1)z=z*a%p;return z;}
function data(p){
 const inv=pow(25,p-2,p),alpha=73*inv%p,beta=mod(-28*inv,p);
 let x=1,y=0,m=0,c=-1;
 do{if(x===alpha&&y===beta)c=m;
  const t=(49*x+120*y)%p;y=(20*x+49*y)%p;x=t;m++;
 }while(x!==1||y!==0);
 const fix=c<0?0:m%2?1:c%2?0:2;
 return [m,c,fix,c<0?m:(m+fix)/2];
}
const S=[0,0,0,0],special={};
for(let p=7;p<=N;p++)if(P[p]){
 const a=data(p);S[0]++;S[1]+=(a[1]>=0);S[2]+=a[0];S[3]+=a[3];
 if([7,11,127,163,13121,82241].includes(p))special[p]=a;
}

if(String(S)!=="3242,2327,16278812,8874629"||
   String(special[13121])!=="6561,1021,1,3281"||
   String(special[163])!=="27,-1,0,27")throw Error("census");
~~~
