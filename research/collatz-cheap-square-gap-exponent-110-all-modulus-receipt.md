# The next cheap-gap successor, 110, also passes every finite modulus

After the [prime-square exclusions through 108](https://github.com/eliottcassidy2000/abstract-structures/blob/defe06d647479262bf70ac53e514696dcf916af1/abstract-concepts/collatz-cheap-square-gap-successor-excludes-through-108.md), the first open successor exponent is 110. For the exact Collatz word **(2,1,2,3,110)**, there are simultaneous local roots of the first and last square sums over every $\mathbb Z_p$. At 2 and 3 the roots can be required even and divisible by 3, respectively, so every finite modulus passes even with the cycle's two root divisibility marks. This is not an integral square-mark pair or a cycle.

## One exact exponent cylinder

Put $C=2^{110}$ and $M=512C$. The start is $x=x_0+Mj$, with $0<x_0<M$ and
```
x0 = 337777073002957017085638213877824185,
243x0+613 = 256C (mod 512C).
```
The first four steps send $x$ to $(81x+119)/256$. The replay checks the exact first four valuations at $x_0$; the final congruence forces valuation 110 at the last edge. All congruences are invariant under adding $M$. The first and last square sums are $A+Bj$ and $F+Dj$, where
```
A=(7x0+1)/4, B=896C,
F=((C+3)(81x0+119)+256)/(256C), D=162(C+3).
DA−BF=−8(47C+253).
```
This is the next marked version of the [1440 false pass](https://github.com/eliottcassidy2000/abstract-structures/blob/a757ef43a5d4ff16d3ff4150f5e7352b83a71a9a/abstract-concepts/collatz-square-mark-1440-false-pass-and-31-move-surcharge.md): at exponent 110 *no increase in modulus* can provide the next veto.

## Complete local certificate

The only special primes other than 2, 3, and 7 come from the factors
```
47C+253 = 63 · 715778777531 · 1352938370375238919577,
C+3 = 7 · 139 · 11497 · 116038512091738030335866167.
```
At 2 take $j=4$: both sums have valuation two and unit 1 mod 8. At 3 take $j=3$: both have valuation two and unit 1 mod 3. At 7 take $j=0$: both sums are 2 mod 7.

At a prime dividing $47C+253$ outside this small bank, both slopes are units and $BD$ is a square unit (verified below). So the conic $Dt^2-Bu^2=DA-BF$ has a solution mod $p$ with both coordinates nonzero, with a unit derivative. At a prime dividing $C+3$ outside the small bank, $D=0$ mod $p$ and $F$ is a nonzero square; choose $t=1$ and a nonzero $u$. Again the partial derivative in $u$ is a unit. At all remaining primes, both slopes and the determinant are units. The two translated square sets each have size $(p+1)/2$ and meet; the pair cannot be $(0,0)$, so a unit derivative lifts. Recover $j$ from a unit slope. CRT combines these local roots and parameters to satisfy any finite modulus on the exact word, with the two root divisibilities retained.

The integer target is different. For roots $t=6v,u=6w$ it is the marked Pell equation
```
X² − dY² = N,    X=2^58 w, Y=9v,
d=(2^110+3)/7,   N=(47·2^110+253)/63.
```
This has not been decided here; the [exponent-38 result](https://github.com/eliottcassidy2000/abstract-structures/blob/81aafeb8a0fa6ea8d661f7e38fea59fb02e10286/abstract-concepts/collatz-first-local-survivor-pell-cycle-veto.md) is a precedent for an integral obstruction after an all-modulus pass, not a proof at 110.

## Exact certificate replay
```js
const abs=x=>x<0n?-x:x,gcd=(a,b)=>b?gcd(b,a%b):abs(a);
function pow(a,e,p){let r=1n;for(;e;e>>=1n,a=a*a%p)if(e&1n)r=r*a%p;return r}

function mod(x,p){return (x%p+p)%p;}
const cert=[
 [2484109588823170967n,[2n,7n,7n,43n,47n,53n,61n,7333n,529043n]],
 [34777534243524393539n,[2n,7n,2484109588823170967n]],
 [1352938370375238919577n,[2n,2n,2n,47n,25243n,16111n,8847624937n]],
 [116038512091738030335866167n,[2n,3n,281n,1979n,34777534243524393539n]]
], verified=new Set();
function prove(p){
 if(verified.has(p))return;
 const entry=cert.find(([n])=>n===p);
 if(!entry){if(p>10n**13n||p<2n)throw Error("unknown");for(let d=2n;d*d<=p;d++)if(p%d===0n)throw Error(p);}
 else{const factors=entry[1];
  if(factors.reduce((x,y)=>x*y,1n)!==p-1n)throw Error("factor");
  for(const q of new Set(factors)){prove(q);let has=false;
   for(let a=2n;a<=100n;a++)if(pow(a,p-1n,p)===1n&&gcd(pow(a,(p-1n)/q,p)-1n,p)===1n){has=true;break;}
   if(!has)throw Error([p,q]);
  }
 }
 verified.add(p);
}
const C=1n<<110n,M=512n*C,g=256n*C-613n;
let x0=-1n;for(let i=0n;i<243n;i++)if((g+i*M)%243n===0n)x0=(g+i*M)/243n;
let x=x0;for(const a of [2n,1n,2n,3n,110n]){const z=3n*x+1n;if(z%(2n<<a)!==(1n<<a))throw Error("word");x=z>>a;}
const A=(7n*x0+1n)/4n,B=896n*C,F=((C+3n)*(81n*x0+119n)+256n)/(256n*C),D=162n*(C+3n);
if(D*A-B*F!==-8n*(47n*C+253n))throw Error("conic");
const split=[715778777531n,1352938370375238919577n], deg=[139n,11497n,116038512091738030335866167n];
if(63n*split[0]*split[1]!==47n*C+253n||7n*deg.reduce((x,y)=>x*y,1n)!==C+3n)throw Error("factorization");
for(const p of [...split,...deg])prove(p);
for(const p of split)if(pow(mod(B*D,p),(p-1n)/2n,p)!==1n)throw Error("split");
for(const p of deg)if(pow(mod(F,p),(p-1n)/2n,p)!==1n)throw Error("degenerate");
for(const [p,j] of [[2n,4n],[3n,3n],[7n,0n]])for(let z of [A+B*j,F+D*j]){
 let s=0;while(z%p===0n){z/=p;s++;}
 if(s!==(p===7n?0:2)||z%(p===2n?8n:p)!==(p===7n?2n:1n))throw Error("small");
}

```
