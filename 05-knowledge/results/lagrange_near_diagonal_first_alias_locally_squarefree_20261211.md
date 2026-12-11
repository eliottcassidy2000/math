# The first near-diagonal alias survives a growing squarefree sieve

**PROVED:** the sharp first-alias constants remain valid after excluding every prime square up to a growing cutoff from all four entries. Imposing oddness as well raises both constants by exactly √2. This does **not** assert global squarefreeness, or joint cell membership in the energy bank.

This follows [Nemenyi's sharp unsieved constants](nemenyi_short_ratio_sharp_first_alias_20261211.md). The transfer is to **sieve the family of solutions on the exact determinant line**, not to require one fully fixed residue class for the entire family. The latter would cost a primorial-square step in an interval with only polylogarithmically many solutions.

## Statement

Fix A>0, let p tend to infinity through odd primes, and define

    z = min((log p)/100, (log p)^A).

Keep reduced ratios d/e, 1≤d,e≤Y, with |d−e| ≤ e/(1+log e)^A, and exclude every d or e divisible by ℓ² for a prime ℓ≤z. In the **odd** variant require both entries to be odd too. Set s=1 for the first bank and s=2 for the odd variant. Set c=2 in the two-sided bank and c=1 if restricted to one side of 1. The first modular collision occurs at height

    (1+o(1)) R,       R = √(s p/c) · ((log p)/2)^(A/2).

The upper bounds use two distinct reduced ratios with cross determinant exactly sp (up to sign for the inverted one-sided bank). For each fixed height slack above R the construction yields ≫_A,slack (log p)^A legal witnesses, not only one.

The lower bound uses the same determinant subtraction as the unsieved note: the absolute determinant is at most cY·Y/(1+log Y)^A. It must be a nonzero multiple of p; when all entries are odd it is even, so a nonzero multiple of 2p. The local square restrictions cannot weaken either lower bound.

## Choose the shift, then sieve the free parameter

Let L=∏_(ℓ≤z, prime)ℓ². We only use elementary bounds θ(z)=O(z) and π(z)=O(z/log z), with θ(z)≤4(log 2)z adequate here. For completeness, the sum of log primes in (m,2m] is at most log binom(2m,m)≤2m log 2; sum dyadic intervals up to the first power of two ≥z for the displayed constant. The π bound follows by separating primes ≤√z. Hence L≤p^(8 log(2)/100), far smaller than √p times any fixed negative power of log p.

Fix small ε>0 and H=(1+ε)R. In each case choose a positive multiple a of L with a∼p/(cH), by rounding; the rounding error is O(L)=o(p/H). In the rest of the proof choose a small fixed δ>0 depending on ε. All displayed solution intervals give e,g=(1+O(δ)+o(1))H, with both signs allowed for the bounded relative error. Thus all entries are below (1+O(ε))R and the two width inequalities hold, since the squared height has a fixed slack that dominates the δ perturbation.

**Two-sided.** Put b=a+1 and solve a g+b e=p. The integer solutions run along (e,g)=(e₀+at,g₀−bt). Keep just those e within δH of p/(a+b), which also keeps g within δH of that center since a/b→1. There are ≍_ε H/a consecutive t. Use the ratios (e+s a)/e and (g−s b)/g. The determinant is sp. The gcds are one: any common divisor divides sp, entries are smaller than p, and if s=2 we impose oddness below. Moreover e≡p (mod L), and e+s a≡p (mod L). Thus neither is divisible by any of the screened prime squares.

**One-sided.** Use e=a g−p and take g within δH/a of p/(a−1). Then e−g=(a−1)g−p and e,g both remain near H. Use (e+s a)/e and (g+s)/g. The determinant is sp, the gcd argument is identical, and e and e+s a are both −p modulo L. This gives both ratios above 1. Invert both to put them below 1 if desired. Inversion changes the width bound by a 1+o(1) factor while the construction used fixed slack.

In either case there remain ≍_ε H/a ≍_A,ε (log p)^A consecutive choices of a single free integer. The two remaining entries are g and g−s b or g+s. The coefficient of the free parameter in g is a unit modulo every ℓ²|L: it is −b≡−1 in the two-sided case and 1 in the one-sided. For the prime 2, in the unmarked two-sided bank choose g≡2 mod 4, and in the one-sided bank choose g≡1 mod 4; this avoids a multiple of 4 in either entry. In the odd bank simply choose g odd. Together with the other two odd entries e,e+s a this gives the required oddness.

## Why the small-square sieve does not eat the solution line

Write T for the length of the free-parameter interval. At any odd prime ℓ≤z, the remaining entries forbid at most two parameter residues modulo ℓ². Fix a sufficiently large absolute B₀. Impose one admissible class for each prime up to B₀ (including the mark at 2). CRT fixes the parameter to one class modulo a constant M₀, leaving U=T/M₀+O(1) choices. For every B₀<ℓ≤z at most 2(U/ℓ²+1) of these choices are forbidden. The aggregate is at most

    2U Σ_(ℓ>B₀) 1/ℓ² + 2π(z) = U/4 or less in the first term, plus o(U),

on taking B₀ large enough, since z≤(log p)^A and π(z)=o((log p)^A). Hence a fixed positive proportion of those U survive. All congruence restrictions were on the actual determinant line, so every surviving witness hits exactly the first allowed multiple of p. Finally send ε to zero.

The distinction from full squarefreeness is sharp at the level of this argument: the bound spends an additive unit for each tested prime. Extending the cutoff to all prime squares needs cancellation or an average over the shift a, not another fixed congruence choice. Likewise, a same-cell condition on numerator and denominator is an additional read not enforced by the width bound.

## Replay

The script checks 320 fixed-slack examples at five Mersenne prime moduli, four A values, both choices of c and s, and cutoffs 2, 3, 5 and 7. It uses 4,160 exact determinant, gcd and local-square checks on the accepted witnesses. Width and finite height use floating-point slack, not asymptotic certification.

```js
const mod=(x,n)=>(x%n+n)%n;
const gcd=(a,b)=>b?gcd(b,a%b):a;
let witnesses=0, exact=0, maxima=[0,0];
for(const exponent of [61n,89n,107n,127n,521n])for(const A of [.5,1,2,3])for(const c of [1,2])for(const s of [1,2])for(const z of [2,3,5,7]){
 const p=(1n<<exponent)-1n,L=[2,3,5,7].filter(l=>l<=z).reduce((t,l)=>t*BigInt(l*l),1n);
 const log=Math.log(Number(p)),R=Math.sqrt(s*Number(p)/c)*(log/2)**(A/2);
 const H=1.6*R, target=BigInt(Math.floor(Number(p)/(c*H)));
 const a=target-target%L;
 if(a<2n)throw Error("increase heights");
 const b=c===2?a+1n:1n,k=BigInt(s), center=c===2?p/(a+b):p/(a-1n);
 let found=false;
 for(let off=-80;off<=80;off++){
  let e,g;
  if(c===2){e=center+mod(p-center,a)+BigInt(off)*a;g=(p-b*e)/a;}
  else {g=center+BigInt(off);e=a*g-p;}
  const d=e+k*a,f=c===2?g-k*b:g+k;
  if([e,g,d,f].some(n=>n<=0n||n>=p))continue;
  if(s===2&&[e,g,d,f].some(n=>n%2n===0n))continue;
  if([2,3,5,7].some(l=>l<=z&&[e,g,d,f].some(n=>n%BigInt(l*l)===0n)))continue;
  const W=(x,y)=>Math.abs(Number(x-y))*(1+Math.log(Number(y)))**A/Number(y);
  if(W(d,e)>1||W(f,g)>1)continue;
  if(d*g-f*e!==k*p||gcd(d,e)!==1n||gcd(f,g)!==1n)throw Error("determinant or gcd");
  const h=Math.max(...[e,g,d,f].map(Number))/R;
  if(h>2.5)continue;
  exact+=3+4*[2,3,5,7].filter(l=>l<=z).length;
  maxima[c-1]=Math.max(maxima[c-1],h);found=true;break;
 }
 if(!found)throw Error("no finite-slack witness "+[exponent,A,c,s,z]);
 witnesses++;
}
console.log({witnesses,exact,maxima});
```
