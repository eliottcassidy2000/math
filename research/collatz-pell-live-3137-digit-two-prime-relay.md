# A raw read mod 5 resolves the blind branch of the 3137 relay

The [3137 relay](https://github.com/eliottcassidy2000/math/blob/b88a414cf31404ab6503efc4d18482fac82a852a/research/collatz-pell-3137-relays-first-live-523-digit.md) and the [37643 continuation](https://github.com/eliottcassidy2000/math/blob/5976935f0ee9b1ed3fe33d1c7cf364dfdb581a29/research/collatz-pell-37643-unfolded-relay-for-first-3137-digit.md) supply the next live digit on a known branch. The branch ambiguity even at arbitrarily fine older-anchor precision is [real](https://github.com/eliottcassidy2000/math/blob/b9917f1092c181c13581267cfef5e7da1ef21f86/research/heraclitus_collatz_pell_523_29_branch_blind_spot_all_precisions.md), but a separate raw read modulo **5** removes it everywhere, even in the exceptional cell B≡122 mod 523. The pair of raw reads (5,37643) thus recovers both the signed branch and the live digit. This corrects the initial draft: 12547 and 25097 have Pell orders dividing 12546 and 25098, *not* periods divisible by 3137. An injective finite prefix on either board is not a relay if the full clock does not carry the required factor.

## Proof

Write X+Y√6=(6+√6)(5+2√6)^e in the norm-30 coordinates of the [actual sharp length-32 pair](https://github.com/eliottcassidy2000/math/blob/559fe5ecfbd75fc8280cc6d37c821e002a9dd6df/research/collatz-shared-seed-raw-square-joins-sharp-32.md). Its raw seed coordinate is B=(92064214136+2·3^18 X²)/14755320499. All permitted rungs satisfy B≡0 mod 256. Since U^8≡1+80√6 mod 256 and X is even, the numerator mod 256 depends only on e mod 8: multiplying by U^8 changes X by a multiple of 32 and changes X² by a multiple of 128. The eight checks give exactly e≡0 or 5 mod 8. These are respectively the even and odd signed phases.

Modulo 5 the unit has period four, so one needs only e≡0 or 1 mod 4. Substitution gives **B≡1 for the even branch and B≡2 for the odd branch**. The smaller primes 2 and 3 cannot do this: B is always even and its common ternary cylinder has B≡2 mod 3. This is why adding an older-anchor precision digit and adding a new modulus are different operations.

At 37643, U has order 6274=2·3137. On either exponent parity the 3137 raw residues are distinct; the two lists agree because adding 3137 negates the two Pell coordinates. The extra mod-5 read tells which parity to use, so 37643 then recovers e mod 3137. With the earlier coarse 3137 mark and the branch, the return formula in the first link recovers the first live digit. No interpretation of this as global Collatz descent is needed.

```js


const mod=(x,p)=>(x%p+p)%p;
const mul=(a,b,p)=>[mod(a[0]*b[0]+6n*a[1]*b[1],p),mod(a[0]*b[1]+a[1]*b[0],p)];
const unit=[5n,2n],seed=[6n,1n],N=1396758314638357n;
function pw(n,p){let b=unit,a=[1n,0n];for(;n;n>>=1n,b=mul(b,b,p))if(n&1n)a=mul(a,b,p);return a;}
function pow(a,n,p){let b=1n;for(;n;n>>=1n,a=a*a%p)if(n&1n)b=b*a%p;return b;}
function inv(a,p){return pow(mod(a,p),p-2n,p);}

const assert=x=>{if(!x)throw Error("check");};
const label=(e,p)=>mod((92064214136n+2n*3n**18n*mul(seed,pw(e,p),p)[0]**2n)*inv(14755320499n,p),p);
assert(pw(8n,256n).join()==="1,80");
let ph=[];for(let e=0n;e<8n;e++){
 const [x]=mul(seed,pw(e,256n),256n);
 if((92064214136n+2n*3n**18n*x*x)%256n===0n)ph.push(e);
}
assert(ph.join()==="0,5");
assert(pw(4n,5n).join()==="1,0"&&label(0n,5n)===1n&&label(1n,5n)===2n);
const P=37643n;
assert(pw(6274n,P).join()==="1,0"&&pw(3137n,P).join()==="37642,0"&&pw(2n,P).join()!=="1,0");
const even=new Map,odd=new Set;
for(let j=0n;j<3137n;j++){even.set(String(label(2n*j,P)),j);odd.add(String(label(2n*j+3137n,P)));}
assert(even.size===3137&&odd.size===3137&&[...odd].every(x=>even.has(x)));
assert(pw(12546n,12547n).join()==="1,0"&&pw(25098n,25097n).join()==="1,0");

```
