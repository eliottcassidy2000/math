# The surviving square-join pair has an independent 19 × 41 × 641 seam read

Start with the [actual length-(32,32) Pell witness and every-rung lift](https://github.com/eliottcassidy2000/math/blob/05fa949fa9e98f95fe53416f1b30bc368630aaa4/research/collatz-first-shared-raw-square-survivor-length-32.md), keeping the two raw rival endpoints z₁,z₂ and their respective first landings y₁,y₂ in the same seed B frame. There is a precise seam law rather than just a congruence collision:

- For the fixed tape pair, **all possible shared seeds** have B≡2,3,9 mod 19, and every lift of each of these three classes occurs for every k≥7.
- The first pair y₁,z₁ never agrees mod 19. The second y₂,z₂ agrees exactly on B≡9. The five labels n,y₁,y₂,z₁,z₂ in the three cases are respectively (16,15,4,5,2), (17,7,11,18,12), and (4,16,15,1,15). Any page-size label 4x±1 with a fixed sign convention on this rail has the same equality pattern.
- On the constructed Pell progression for every k≥7, the joint seed profiles at 19,41,641 have respectively 3,7,107 residue classes, with **every Cartesian combination** and independent arbitrary prime-power lifts. Neither landing agrees with its own rival mod 41. Mod 641 only the first has a seam, at B≡385. Thus imposing the second seam mod 19 and the first seam mod 641 leaves exactly 1/321 of this Pell phase period. At precisions 19^a,641^b the fraction is 1/(321·19^(a−1)·641^(b−1)). The count is in the specified exponent progression, not a density among all Collatz seeds.

## Why all shared seeds are confined to three mod-19 classes

For the fixed two tapes the exact square equation is 3x²−2y²=10. Put X=3x,Y=y. Every integral norm-30 solution, up to overall sign and conjugation, is generated from (6,1) by integer powers of U=5+2√6. Indeed normalize positive X+Y√6 to [√30,U√30) by a unit power. Then 0≤Y<2√30, and the only solutions are (6,1) and (18,7); the second is (6−√6)U. Conjugation does not change X², hence it does not change the seed B recovered below.

Write P=14755320499 and E=P−1. The necessary odd guard X²≡9C mod P is unchanged on every rung. In the norm-30 conic at most four pairs (X,Y) solve it modulo P, and the four displayed exponent residues in the replay give distinct such pairs, all with exponent 1 mod 3. The replay certifies P prime by finding a base whose order modulo each prime divisor is divisible by the prime 1614721>√P. Direct modular powering gives U^E=1 and U^(E/3)≠1 at P, with v₃(E)=1. Therefore any allowed exponent is 1 mod 3. Project the six such phases modulo the order 18 at 19. The seed is read from the first raw sum by
`
 B = 2 [X²·3^21 + 9(c+7P)] / (27P),      c=34809077711.
`
Those six phases give precisely the three classes above. This necessity does not assume a particular dyadic root.

## Prime-power lifting and synchronized seams

At any fixed k, take the witness exponent lift N_k=N₀+E·j and then progress with step E·2^t sufficiently divisible by two to preserve the dyadic guard. This leaves the same odd factor of the step. At p=19,41,641, respectively, U has order o=18,42,642. The step has order s=3,7,107 in the p-pair, with no repeated seed values in that cycle. The replay also checks U^o=(1,b) modulo p² with v_p(b)=1. At each of the named phase classes, X,Y are nonzero mod p. Raising U^o to p^j raises the valuation of its second entry to j+1, by the binomial expansion; its first entry minus one has twice that valuation by norm one. Therefore one further exponent digit changes X² and the seed B by a unit times p^(j+1). All lifts are reached exactly once per phase period s p^(a−1) modulo p^a. These three periods are coprime at every precision, so CRT gives the full rectangle, along the *same exponent* and the same original seed. Each seam that exists mod p persists at exactly one fine B residue per level, because its label difference is affine and has a unit slope modulo p. The absence on the other marked pages follows already modulo the underlying prime.

All such lifts retain the real first meetings: whatever residues are imposed, take a sufficiently large positive exponent in the joint class and apply the affine path separation. A seam here is equality modulo the named modulus, not equality of the physical endpoints.

```js
const output=console.log;
const mod=(x,p)=>(x%p+p)%p;
const mul=(a,b,p)=>[mod(a[0]*b[0]+6n*a[1]*b[1],p),mod(a[0]*b[1]+a[1]*b[0],p)];
const unit=[5n,2n],seed=[6n,1n],N=1396758314638357n;
function pw(n,p){let b=unit,a=[1n,0n];for(;n;n>>=1n,b=mul(b,b,p))if(n&1n)a=mul(a,b,p);return a;}
function pow(a,n,p){let b=1n;for(;n;n>>=1n,a=a*a%p)if(n&1n)b=b*a%p;return b;}
function inv(a,p){return pow(mod(a,p),p-2n,p);}
const prime=14755320499n,E=prime-1n;
const gcd=(a,b)=>b?gcd(b,a%b):a;
const assert=(x,m)=>{if(!x)throw Error(m);};
const q=1614721n;
for(let j=2n;j*j<=q;j++)assert(q%j!==0n,"factor prime");
assert(E%q===0n&&q*q>prime&&pow(2n,E,prime)===1n&&gcd(pow(2n,E/q,prime)-1n,prime)===1n,"prime certificate");
assert(E%9n!==0n&&E%3n===0n&&pw(E,prime).join()==="1,0"&&pw(E/3n,prime).join()!=="1,0","order divisible by 3");
const starts=[4920977179n,5666050279n,12298637428n,13043710528n];
const target=9n*60586259651158916n,states=new Set;
for(const j of starts){const [x,y]=mul(seed,pw(j,prime),prime);assert(j%3n===1n&&mod(x*x-target,prime)===0n,"marked odd phase");states.add([x,y].join());}
assert(states.size===4,"four roots");
const h=3n**21n,G=2n**32n+h,C=34809077711n;
function label(x,p){return mod(2n*(x*x*h+9n*(C+7n*G))*inv(27n*G,p),p);}
const w="00100011011011011111111111001011",v="00001011111111101111111100001011";
function five(B,p){
 const n=mod(B-5n,p),y=mod(3n*B*inv(2n,p)-7n,p),z=mod(9n*B*inv(4n,p)-10n,p);
 function rival(x,W){for(const b of W)x=mod(b==="0"?2n*x:(2n*x-1n)*inv(3n,p),p);return x;}
 return [n,y,z,rival(y,w),rival(z,v)];
}
let L=[];
for(const [p,o,s] of [[19n,18n,3],[41n,42n,7],[641n,642n,107]]){
 const uo=pw(o,p*p);assert(uo[0]===1n&&uo[1]%p===0n&&uo[1]!==0n&&E%p!==0n,"unramified phase increment");
 let [x,y]=mul(seed,pw(N,p),p),start=[x,y].join(),step=pw(E,p);const vals=new Set,eq=[],eq1=[];
 do{assert(x&&y,"regular slope");const b=label(x,p);vals.add(String(b));const a=five(b,p);if(a[2]===a[4])eq.push(String(b));if(a[1]===a[3])eq1.push(String(b));[x,y]=mul([x,y],step,p);}while([x,y].join()!==start);
 assert(vals.size===s&&eq.join()===(p===19n?"9":"")&&eq1.join()===(p===641n?"385":""),"phase count");
 L.push([String(p),vals.size,eq,eq1]);
}
const all=new Set;for(let j=1n;j<18n;j+=3n)all.add(String(label(mul(seed,pw(j,19n),19n)[0],19n)));
assert([...all].sort().join()==="2,3,9","all marked seeds mod 19");
for(const b of [2n,3n,9n])output([String(b),five(b,19n).map(String)]);
output(L);

```
