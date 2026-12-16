# Exactly which K=2 slack families can support prime swaps?

Extend the [slack-one certified family](https://github.com/eliottcassidy2000/math/blob/5740f1ad0659ad52c7ec976b425aa91a4f4159d5/research/gilbreath-clean-prime-swap-cap-slack-one-certified-family.md) for the eleven-mark clean wheel. For fixed nonnegative slack s in the K=2 branch:

* All s≡2 mod 3 are excluded (the known local obstruction).
* Exactly two more slacks in the remaining classes are excluded: **49 and 283**. They pass the local prime screen on suitable branches, but one of their quadratic prime candidates factors over the rationals. The small exceptions cannot give an ordered four-prime swap above 335 either.
* For every other s there is an explicit integral progression on which all four prime polynomials are irreducible and have no local obstruction. Consequently [Schinzel's Hypothesis H](https://pldml.icm.edu.pl/pldml/element/bwmeta1.element.bwnjournal-article-aav4i3p185bwm) gives infinitely many such swaps for every surviving s. The classification of local obstructions and of the two global factor exclusions is unconditional, not the infinitude.

## Parameter and local screen

Set k=2s+1. With t≡s mod 2 and t²≡s²+2 mod k put a=(t²−s²−2)/k, c=2a+s−t, d=2a+s+t and b=(a−1)cd/2. The four prime candidates are a,c,d,b plus 11. Fix one admissible t₀ modulo 2k and put t=t₀+2kx. Then a=a₀+4t₀x+4kx² is integral and even. These polynomials are positive and give a<c≤d<b for sufficiently large positive x. The identity 4t²−9=k(4a+k−2) supplies all t classes: at every odd prime q≠3 dividing k, one chooses either 2t≡3 or 2t≡−3 modulo the full prime power. The choices glue independently.

At 3, s≡0 allows t≠0 mod 3, while s≡2 gives no suitable t. For s≡1 the condition is exactly a≡2 mod 3, since t≡0 and c=d=2a+1 mod 3. If e=v₃(k)=1 this is automatic for the single 3-primary root class. If e≥2 it holds exactly on the two classes 2t≡±3 mod 3^e: writing 2t=3y reduces the extra congruence to y²≡1 mod 3^{e−1}. These classes always exist. In particular the number of locally admissible progressions modulo 2k is 2^ω(k away from 3), multiplied by 2 if e≥2, for s≠2 mod 3.

No other prime can be a fixed divisor of the four-product on those branches. If p∤2k, varying x varies t freely and the four polynomials in t have degrees 2,2,2,6 with nonzero leading coefficients. If p|k and p≥5, t is fixed and nonzero mod p, and varying x varies a freely. Degrees in a are 1,1,1,3. Thus p≥13 cannot obstruct. The small prime replay below checks p=5,7,11 for every s residue and every allowed fixed t. At 2 each candidate is odd. CRT lets one avoid any finite list of primes simultaneously.

## Global reducibility screen

For a+11 the discriminant condition reduces to asking whether ((s-11)^2-130) is a square. The difference of two integer squares cannot be 130≡2 mod 4. For c+11 and d+11 the quadratic discriminant is ((2s-45)^2-2080). Its square cases have ((2s-45-h)/2) and ((2s-45+h)/2) as opposite-parity integers of product 520. The positive sums are 521,109,53,73; the negative sums yield no nonnegative s. Hence s∈{49,59,77,283}. The mod-3 screen already excludes 59 and 77.

For b+11, write `2(b+11)=H_s(a)=4a³+(2s−5)a²−(2s+1)a+24`. Rational roots of H have numerator dividing 24 and denominator dividing 4. Solving the equation for s gives only the nonnegative case (s,a)=(59,3/4). For any other s, let α be a root of the irreducible cubic H_s. The sextic after the substitution for a could be reducible only if `s²+2+kα` were a square in the cubic field: otherwise any root t has degree two over Q(α), and hence six over Q. A square would have square rational norm, which up to the square multiplier 4 would make
`F(s)=((s+1)²+2)(s−4)²−22(2s+1)³`
an integer square.

It never is. Exact replay checks 0≤s<400000 with only residues s≡1 mod 4 permitted by mod 16. For the tail put J=s²−91s−4271. Then `F=J²−777446s−4271²+26`. For s≥400000, J>1 and `2J−1−777446s−4271²+26>0` by its value and positive derivative at 400000. Hence `(J−1)²<F<J²`. This proves irreducibility for every slack surviving the mod-3 screen.

For s=49, `k(c+11)=(t−18)(2t−63)`; for s=283 it is `(t−12)(2t−543)`. For t>117 and t>579 respectively both factors exceed k, so once their product is divided by k both remaining factors are >1. Below or at those bounds there are no ordered positive even-count candidates above 335 at s=49, and just t=555,579 at s=283; the c prime labels 543,615 are composite. Thus neither exceptional slack produces a quartet.

## Exact certificate for the finite checks

```js
const mod=(x,n)=>((x%n)+n)%n;
for(const p of [5,7,11]) for(let s=0;s<p;s++){
 const k=mod(2*s+1,p);
 const good=(a,t)=>{
  const c=mod(2*a+s-t,p),d=mod(2*a+s+t,p),b=mod((a-1)*c*d*((p+1)/2),p);
  return [a,b,c,d].every(v=>mod(v+11,p)!==0);
 };
 const R=Array.from({length:p},(_,i)=>i);
 if(k){
  const inv=R.find(x=>mod(x*k,p)===1);
  if(!R.some(t=>good(mod((t*t-s*s-2)*inv,p),t)))throw Error('local');
 }else for(const t of R.filter(t=>mod(t*t-s*s-2,p)===0)){
  if(!R.some(a=>good(a,t)))throw Error('fixed-root local');
 }
}
let roots=new Set();
for(const q of [1,2,4])for(let p=-24;p<=24;p++)if(p&&24%p===0){
 const n=-(4*p**3-5*p*p*q-p*q*q+24*q**3),d=2*p*q*(p-q);
 if(d&&n%d===0&&n/d>=0)roots.add((n/d)+':'+(p/q));
}
if([...roots].join()!=='59:0.75')throw Error('cubic');
const F=s=>((s+1n)**2n+2n)*(s-4n)**2n-22n*(2n*s+1n)**3n;
for(let s=0n;s<16n;s++)if(s%4n!==1n&&[0n,1n,4n,9n].includes(mod(F(s),16n)))throw Error('mod16');
function sqrt(n){
 if(n<2n)return n;
 let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));
 for(;;){const y=(x+n/x)/2n;if(y>=x)return x;x=y;}
}
for(let s=1n;s<400000n;s+=4n){
 const f=F(s);if(f>=0n&&sqrt(f)**2n===f)throw Error('norm');
}
let data=[];
for(const [s,T] of [[49,117],[283,579]])for(let t=1;t<=T;t++){
 const a=(t*t-s*s-2)/(2*s+1),c=2*a+s-t,d=2*a+s+t,b=(a-1)*c*d/2;
 if(Number.isInteger(a)&&a%2===0&&c%2===0&&a+11>335&&c>a&&b>d)
  data.push([s,t,c+11]);
}
if(JSON.stringify(data)!=='[[283,555,543],[283,579,615]]')throw Error('exceptions');
```

These are prime labels of clean CRT comparisons, not a proof of prime endpoint packets or of Gilbreath.
