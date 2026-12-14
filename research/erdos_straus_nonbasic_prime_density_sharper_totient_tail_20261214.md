# A sharper certified density for nonbase double Type II rows

For numerator 4, the limiting density **among primes** of at least one nonbase doubled Type II row with Y<p lies in **(0.040173%, 0.040182%)**. This refines the [0.0401%–0.0411% certificate](https://github.com/eliottcassidy2000/math/commit/08cc69927c2f391ec146ba74faac02e3b22c2ef4). The [prime-box total-variation transfer](https://github.com/eliottcassidy2000/math/commit/e162fed97e861911065f709a74e80bccfe07ae0f) identifies the answer with a compatible Haar unit, rather than with independent row events. No first-witness, ordinary-double, or Type I claim is made.

The finite bank consists of the first three Pell rungs with seed cutoffs 600, 6 and 2. There are 3,961 distinct row–residue classes. The exact two-term Bonferroni lower bound, rounded outward on scale 10¹⁶, is 0.0004017311908489; the finite union upper bound is 0.0004017716062505. A pair intersects only when its two residues agree modulo the gcd of its moduli, and its overlap is then the reciprocal totient of their least common multiple. These are named CRT overlap counts, not an independence estimate.

The main improvement is a sharper certified bound for every odd modulus q:
```
φ(q) ≥ q^(99/100)/3.
```
For primes p≥31, (p−1)/p^(99/100)≥1 because it is increasing and the assertion at 31 is an integer power comparison. Higher prime powers only improve the ratio. Among smaller odd primes the product of all ratios exceeds 1/3 by the displayed integer check; each individual ratio is at most 1, so removing any of them cannot hurt. (Alternatively verify each small ratio separately.) Every Pell modulus is odd and, for rung j≥1, is at least (16h)^(2j+1).

Consequently the omitted mass after cutoff H at rung j is at most 3·16^(−a) times the tail of Σ τ(h)h^(−a), for a=99(2j+1)/100. Use Σ_(h≤t)τ(h)≤t(1+log t) and partial summation to bound that tail by
```
a H^(1−a) [(1+log H)/(a−1) + 1/(a−1)²].
```
With log 600<7, log 6<2 and log 2<1, exact rational envelopes bound the first three remainders by 3.51·10⁻⁸, 1.14·10⁻⁸ and 5.73·10⁻¹⁰. The sum over all j≥4 is below 10⁻¹⁰ using ζ(a)≤1+1/(a−1) and the geometric ratio 16^(−198/100)<1/128. Thus the complete added tail is less than 4.72·10⁻⁸.

## Exact replay

```js
const m=4,H=[0,600,6,2],S=10n**16n;
function gcd(a,b){while(b)[a,b]=[b,a%b];return a;}
function phi(n){let z=n;for(let p=2;p*p<=n;p+=p===2?1:2)if(n%p===0){z-=z/p;while(n%p===0)n/=p;}return n>1?z-z/n:z;}
function ds(h){const a=[];for(let i=1;i*i<=h;i++)if(h%i===0){a.push(i);if(i*i<h)a.push(h/i);}return a;}
const A=[];for(let j=1;j<H.length;j++)for(let h=1;h<=H[j];h++){
 let B=m*m*h,s=1,v=1;for(let i=0;i<j;i++){s+=B*v;v+=s;}
 const q=B*s*v-1, f=phi(q);if(!Number.isSafeInteger(q))throw Error("width");
 A.push([q,f,ds(h).map(g=>(q-(m*g*s*s)%q)%q)]);
}
let lo=0n,hi=0n,pairTop=0n,cnt=0;
for(let i=0;i<A.length;i++){
 const [q,f,R]=A[i]; const F=BigInt(f);cnt+=R.length;
 lo+=S/F*BigInt(R.length);hi+=(S+F-1n)/F*BigInt(R.length);
 for(let k=0;k<i;k++){
  const [d,e,T]=A[k],g=gcd(q,d);
  let c=0;
  for(const r of R)for(const t of T)if((r-t)%g===0)c++;
  if(c){const den=F*BigInt(e)/BigInt(phi(g));pairTop+=(S+den-1n)/den*BigInt(c);}
 }
}
if(String(cnt)!=='3961'||lo-pairTop!==4017311908489n||hi!==4017716062505n)throw Error('finite bank');


const small=[3n,5n,7n,11n,13n,17n,19n,23n,29n],P=small.reduce((a,b)=>a*b,1n),Q=small.reduce((a,b)=>a*(b-1n),1n);
if(P**99n>=(3n*Q)**100n||30n**100n<31n**99n)throw Error("totient");
function chkPower(x,d,c,e){if(x**d*e**100n>=c**100n)throw Error("power envelope");}
for(const [d,H,L,u,v,w,x,T] of [[3n,600n,7n,11n,10n,122n,100n,35100n],[5n,6n,2n,115n,100n,11n,10n,11400n],[7n,2n,1n,122n,100n,106n,100n,573n]]){
 chkPower(16n,d,u,v);chkPower(H,d,w,x);
 const a=99n*d,b=a-100n;
 const num=3n*u*w*a*((1n+L)*b+100n);
 const den=(16n**d)*(H**(d-1n))*v*x*b*b;
 if(num*10n**12n>=T*den)throw Error("finite-tail bound");
}
chkPower(16n,9n,13n,10n);
if(128n**100n>=16n**198n)throw Error("geometric ratio");
const tailNum=3n*13n*891n**2n*128n,tailDen=10n*16n**9n*791n**2n*127n;
if(tailNum*10n**10n>=tailDen)throw Error("high rungs");
const tailTop=(35100n+11400n+573n+100n)*10000n;
const finiteLower=lo-pairTop;
if(finiteLower<=4017300000000n||hi+tailTop>=4018200000000n)throw Error("final density");
console.log({cnt,finiteLower:String(finiteLower),hi:String(hi),tailTop:String(tailTop)});

```
