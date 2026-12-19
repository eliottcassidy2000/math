# A four-transfer Pollock cover through 27¼

**Claim.** If Q=x²+3y²>0 is represented with x≡y (mod 2), 7²·13·19=12103 divides Q, and Q≤109a²/4 with a a positive integer, then some integral representative of the same parity has |x|<a and |y|<3a. Thus the split-center packet (a±x,3a±y) has positive shifted indices and keeps the exact tetrahedral and octahedral totals. The theorem does not guarantee four distinct nonzero tetrahedral summands or arbitrary target coverage.

This gives a small explicit mixed bank for [Euler's near-28 strategy](https://github.com/eliottcassidy2000/math/blob/73f7491b37069ad412b95057717df9c078b5dc4b/research/euler-pollock-approach-outer-radius-with-split-depth.md), beyond [Kaczynski's 27 window](https://github.com/eliottcassidy2000/math/blob/ad5e57ee3333d303d5bb5567c6992a6733f2dfc1/research/pollock-split-prime-hexagonal-positivity-49-91.md) and with stronger divisibility than [Shannon's sharp 91 window](https://github.com/eliottcassidy2000/math/blob/8b406dd3c6e5bd4d65a8c1a2c30b2acd1898350c/research/shannon-pollock-sharp-mixed-91-positivity-radius.md). For Q<27a² Kaczynski already gives the conclusion. Here the proof includes the endpoint 109/4.

## Rational two-wall cover

Use u=√−3 and the Eisenstein integer (x+yu)/2 of norm Q/4. At 7, 13 and 19 the prime factors (1±3u)/2, (7±u)/2 and (1±5u)/2 are conjugate and nonassociate (their sums and differences have coprime norms in each case). Norm multiplicity therefore provides all subset sums of the four rotation steps 13−3u, 13−3u, 23+7u, 37−5u, modulo 60°, up to a single overall phase. Indeed these are the prime/conjugate quotients up to positive scalar and unit. At 7 choose three successive allocations, not four independent states. Multiplication by units removes the angular modulus. The 12 distinct resulting choices survive for every initial phase, even if there are additional primes.

Measure angle θ from vertical in the scaled plane (x,√3 y). It suffices to find a transfer and a unit for which |tan θ|/√3=t lies strictly between 1/18 and 9/80, with θ in the small arc about vertical (the opposite arc is equivalent). In that range at Q≤109a²/4,
`x²/a² < (109/4)·243/6643 = 26487/26572 < 1` and
`y²/a² < (109/4)/(3·(1+3/18²)) = 9`.
The transfer choices indeed hit this open target for every initial angle. The following complete, integer-only certificate checks the finite arc cover. In each sector the reduced slope coordinate is b/a for a+bu. The count can change only at an arc endpoint, and all arcs are open, so positive coverage at every endpoint implies positive coverage throughout. The actual translates needed for the initial phase use the negatives of the subset sums; negating them is the same set up to a common rotation (take complementary subsets). The base point 0 is included as a check of the seam. Removing any one factor leaves a hole in this **fixed-arc** cover; that is not a claim of optimality for geometric positivity.

```js
const mul=([a,b],[c,d])=>[a*c-3n*b*d,a*d+b*c];
function norm(z){for(let j=0;j<6;j++){if(z[0]>0n&&z[1]>=0n&&z[1]<z[0])return z;z=mul(z,[1n,1n]);}throw Error("zero")}
function cmp([a,b],[c,d]){return Number(b*c-a*d)>0?1:b*c===a*d?0:-1}
function cover(gens) {
 let bank=[[1n,0n]];
 for (const s of gens)bank=bank.flatMap(r=>[r,mul(r,s)]);
 let I=bank.flatMap(r=>[[norm(mul(r,[18n,1n])),norm(mul(r,[80n,9n]))],[norm(mul(r,[80n,-9n])),norm(mul(r,[18n,-1n]))]]);
 let cuts=[[1n,0n],...I.flat()].sort(cmp).filter((v,i,A)=>!i||cmp(v,A[i-1]));
 const depth=t=>I.filter(([a,b])=>cmp(a,b)<0?cmp(a,t)<0&&cmp(t,b)<0:cmp(a,t)<0||cmp(t,b)<0).length;
 return [I.length,cuts.length,Math.min(...cuts.map(depth))];
}
const g=[[13n,-3n],[13n,-3n],[23n,7n],[37n,-5n]];
if(String(cover(g))!=="32,49,1")throw Error("cover");
for(let j=0;j<g.length;j++)if(cover(g.filter((_,i)=>i!==j))[2]!==0)throw Error("deletion");
```

## Finite cross-check and open question

Directly enumerating the full norm shell for 1≤a≤200 and 27a²≤Q≤109a²/4, 12103|Q, gives six represented shells, all positive. The first is a=112, Q=338884=27a²+196, witnessed by (101,331), giving shifted indices (11,213,5,667). The packet preserves the linear and cubic moments 8a and 56a³+6aQ. As in the earlier notes, this does not show that a given Pollock target admits a represented norm in this bank. An arithmetic follow-up is to bound the set of targets that have a compatible center divisor a and a represented Q in this window.

Numerical bridge: the archive's [modular tournament session](https://github.com/eliottcassidy2000/math/blob/fad94c47592c354fd26c80e12f480dfd410a7899/04-computation/modular_tournament_s18e.py) already puts the three prime labels on the taxicab identity 1729=7·13·19=1³+12³=9³+10³. Here exactly one extra factor of 7 makes the rational arc cover work; the taxicab identity alone does not give the cover.

## Three-transfer improvement and minimal fixed-arc budget

The same open arcs already cover with three **distinct** split primes 7, 13, 127, of product 11557. Use 11+5u, 23+7u, 73+60u as the three rational transfer directions; the last comes from squaring 10+3u of norm 127. In the earlier certificate, `cover([[11n,5n],[23n,7n],[73n,60n]])` is `[16,33,1]`. Thus 11557|Q is a second sufficient condition through 109/4, not a replacement condition for 12103|Q. It uses the same strict rational walls. This is complementary to [Lagrange's fixed-prime 7/13 banks and higher-multiplicity distinctness result](https://github.com/eliottcassidy2000/math/blob/f4ce7c53359f4e75f095d25a8b69bf2971de554f/research/pollock-explicit-mixed-split-banks-above-27.md); neither of the small banks here guarantees distinctness by its mere coverage multiplicity.

Two transfers give at most four directions, hence at most eight target translates. Each arc has width less than √3·(9/80−1/18)<0.1 radians by the derivative bound for arctangent, so eight arcs cannot cover the modulo-60° circle of length π/3. Three is therefore the exact minimum number of independent transfers **for these fixed open arcs and arbitrary starting angle**. This is not an impossibility claim for two arithmetic transfers under additional phase constraints or different positivity intervals. Among multisets of three split primes with product at most 11557, the exact fixed-arc checker finds just (7,13,127), as follows. Repeated primes are included; any relevant prime is ≤11557/49.

```js
const P=[];
for(let p=7;p<=Math.floor(11557/49);p+=6){
 if(Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).some(d=>p%d===0))continue;
 for(let b=1;3*b*b<4*p;b++){
  let a=1;while((a+1)*(a+1)+3*b*b<=4*p)a++;
  if(a*a+3*b*b!==4*p)continue;
  P.push([p,[BigInt(a*a-3*b*b),BigInt(2*a*b)]]);break;
 }
}
let seen=0, winners=[];
for(let i=0;i<P.length;i++)for(let j=i;j<P.length;j++)for(let k=j;k<P.length;k++){
 const t=[P[i],P[j],P[k]];
 if(t.reduce((r,x)=>r*x[0],1)>11557)break;seen++;
 if(cover(t.map(x=>x[1]))[2]>0)winners.push(t.map(x=>x[0]));
}
if(seen!==63||String(winners)!=="7,13,127")throw Error(JSON.stringify([seen,winners]));
```
