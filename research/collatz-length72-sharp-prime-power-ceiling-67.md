# Two lifted reads suffice for the hardest length-72 Pell tape

For the actual length-72 landing-4 tape with 48 odd inverses, the [prime-field ceiling is 71](https://github.com/eliottcassidy2000/math/blob/219c732aa8bad022c0f6ce8e22df840646080876/research/gauss-collatz-length72-veto-sharp-71-common-exponent-ceiling.md), and [five field flags are necessary there](https://github.com/eliottcassidy2000/math/blob/5b75e56dddb89de7ff1be7fcc125518860059bb6/research/collatz-length72-sharp-five-read-bank-and-unique-even-four.md). Allow odd prime powers at primes at least five, with the same fixed projected dyadic, ternary and integrality classes. The exact new answer is:

* **Sharp underlying prime ceiling 67, at arbitrary prime-power precision.**
* **Exactly two prime reads at that ceiling suffice and are necessary:** 11² and 67. They reject both parity branches without a separate read at 7.

The ceiling orders the underlying primes, not the numeric moduli. This prices a single previously excluded tape and does not extend the global reverse-length bound.

## The two-read veto

Let f(e)=F(Av_e²+B) be the cleared third square from the marked-prefix engine, with Pell state (1+√6)(5+2√6)^e. The exact ternary exponents for this tape are 17997742171 and 300427278652 modulo 564859072962; both imply e≡1 mod 3. The two actual projective clocks are:

| Modulus | Period | Square accepts, restricted to e=1 mod 3 |
| --- | ---: | --- |
| 121 | 33 | 10 |
| 67 | 33 | 13, 19, 22 |

There is no common exponent. In particular the 11-adic lift does not act as an independent private digit: it turns the order-three phase into a named order-33 phase that 67 also sees.

## Why even infinite precision below 67 is insufficient

The replay supplies, for each of the four even base classes, one common exponent progression. It has e≡10 mod 33 and gives a **nonzero square** at every field prime 5≤p≤61 except 11. Those unit-square flags are already true at all depths for any exponent preserving these field-clock addresses. The common progression modulus has exactly one factor of 11.

At 11, the unit's third power is ±1 modulo 11. After removing its overall sign, write it as W=1+11Z in the quadratic algebra. Consequently on e=1+3z, the function f(e)/11 has a nonzero first digit derivative in z: f(4)−f(1)≡44 mod 121. The binomial congruence for W^(11^j) now shows that changing z by 11^j changes the next digit by the same unit times that change. At e=10 the first lift is already zero modulo 121. Successively choose the higher 11-adic digits to keep f zero to any requested precision. These choices preserve e modulo 33 and every other field clock: their 11-parts have order at most 11. The shared projected base modulus is prime to 11. Thus every finite bank of prime-power tests below 67 has a common integer exponent; this is local compatibility, not a seed giving an integer square.

No one prime at or below 61 can therefore reject the tape at any power. At 67 the even base classes are compatible with e≡19 mod 33, where f≡1 mod 67 is a unit square and stays a square at all powers. So 67 alone also cannot do it. The two-read optimum follows.

## Exact replay

The displayed projected classes are the even CRT merges from the cited prime-field certificate. The code checks a compatible address in each, their unit flags, the matching clock masks, and the first derivative needed for all higher 11-powers.

```js

const D=16n,H=3n**48n,P=14755320499n,J=3n**20n,K=92064214136n;
const w="001110101111111000101101101101100011011111001110111111100010111111101011";
let c=-7n,h=0;
for(const b of w){c*=2n;if(b==="1"){c-=3n**BigInt(h);h++;}}
const ca=27n*(2n**72n+H),co=c-7n*H,F=D*H*P,A=8n*J*ca,B=ca*K+D*co*P;
function a(x){if(!x)throw Error("certificate");}a(h===48&&w.length===72&&ca===2281197858113038187080539n&&co===-864633781809219128134428n);
const mod=(x,p)=>(x%p+p)%p;
const step=([u,v],p)=>[mod(5n*u+12n*v,p),mod(2n*u+5n*v,p)];
const mul=([a,b],[c,d],p)=>[mod(a*c+6n*b*d,p),mod(a*d+b*c,p)];
function unit(e,p){
 let z=[1n,0n],q=[5n,2n];
 for(;e;e>>=1n,q=mul(q,q,p))if(e&1n)z=mul(z,q,p);
 return z;
}
function val(e,p){const [,v]=mul([1n,1n],unit(e,p),p);return mod(F*(A*v*v+B),p);}
function clock(p,unitsOnly=false){
 const Q=Number(p),sq=new Set(Array.from({length:Q},(_,x)=>BigInt(x*x%Q)));
 if(unitsOnly)sq.delete(0n);
 let x=[1n,1n],t=0,yes=[];
 do{if(sq.has(mod(F*(A*x[1]*x[1]+B),p)))yes.push(t);
 x=step(x,p);t++;}while(!(x[0]===x[1]&&(x[0]===1n||x[0]===p-1n)));
 return [t,yes];
}
for(const [p,want] of [[121n,[33,[10]]],[67n,[33,[13,19,22]]]]){
 const [d,S]=clock(p);a(d===want[0]&&JSON.stringify(S.filter(e=>e%3===1))===JSON.stringify(want[1]));
}
a(val(10n,121n)===0n&&mod(val(4n,121n)-val(1n,121n),121n)===44n);
const U3=unit(3n,11n);a(U3[1]===0n&&(U3[0]===1n||U3[0]===10n));
const witness=[["1503260480308447562442723935190424","6172550460611142739203321941852160"],["4589535710614018932044384906116504","6172550460611142739203321941852160"],["4048244700043313983623107350691224","6172550460611142739203321941852160"],["961969469737742614021446379765144","6172550460611142739203321941852160"]];
const base=[["6583294045204098188508568","91036894907132326434963456"],["52101741498770261405990296","91036894907132326434963456"],["34819450036423699835714968","91036894907132326434963456"],["80337897489989863053196696","91036894907132326434963456"]];
for(let j=0;j<witness.length;j++){
 const [r,M]=witness[j].map(BigInt),[s,m]=base[j].map(BigInt);
 a(M%m===0n&&mod(r-s,m)===0n&&m%11n!==0n&&M%11n===0n&&M%121n!==0n);
 a(r%33n===10n);
 for(const p of [5n,7n,13n,17n,19n,23n,29n,31n,37n,41n,43n,47n,53n,59n,61n]){
  const [d,S]=clock(p,true);a(M%BigInt(d)===0n&&S.includes(Number(r%BigInt(d))));
 }
}
a(val(19n,67n)===1n);

```
