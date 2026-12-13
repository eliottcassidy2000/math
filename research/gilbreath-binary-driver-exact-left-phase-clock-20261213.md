# The exact clock carried left by a sustained binary Gilbreath driver

Use the [marked submask cooling transport](https://github.com/eliottcassidy2000/abstract-structures/blob/b7c12b0c421f879221a67088377f017bad8fbbe3/abstract-concepts/gilbreath-marked-submask-cooling-transport.md) and the [marked all-width contact inverse](https://github.com/eliottcassidy2000/abstract-structures/blob/37d2053dff357de76e1c29bc5491c8eb5ec07354/abstract-concepts/gilbreath-four-vertex-all-width-contact-inverse.md). This note prices the clock *after* a strip has become binary, not how long actual primes stay binary.

Put E for forward time shift, Δ=1+E over F₂. If y is the right binary driver and x is r columns left in a wholly binary strip, the local marked recurrence gives Δ^r x=y. Suppose y is periodic with least monic annihilator M_y(E)=Δ^a g(E), gcd(Δ,g)=1. An annihilator for x is Δ^r M_y. If M_x denotes its least monic annihilator, the annihilator of Δ^r x is precisely M_x/gcd(M_x,Δ^r), since a polynomial P annihilates Δ^r x iff M_x divides P Δ^r. Consequently:

- If a>0, **M_x=Δ^(a+r)g** for every binary initial profile.
- If a=0, the only undetermined exponent is M_x=Δ^b g with 0≤b≤r. Every such b is possible: invert Δ^r by Bézout on the g-sector, then add a homogeneous Δ^r-kernel sequence of exact rank b, e.g. binom(t,b−1) mod 2 (or zero when b=0). Initial strip values are the successive Δ^j of the chosen left sequence at t=0.

To turn this into a clock, write P=2^v q with q odd. Then E^P−1=(E^q−1)^(2^v), and E^q−1 is squarefree. The odd prime-to-two part of the least period is the lcm of the orders of roots of g; the dyadic part is the least power of two at least the maximum multiplicity among all factors of M_x. All statements apply from the time the entire strip is binary; no added transient is needed.

In particular a nonzero driver of dyadic period and Δ-rank a produces a left period **2^ceil(log₂(a+r))**. A constant-one driver has a=1, hence an exact clock of period 2^ceil(log₂(r+1)). The constant-zero driver can have any homogeneous rank 0,…,r instead. This is the distinction between forgetting the initial height and forgetting the initial *phase*. It mirrors the marked integral Fibonacci clock: a smaller shadow does not determine the extension length without the nilpotent rank.

Replay: all nonzero words of periods 1,2,4,8, widths 1,…,12, four fixed initial profiles, 13,152 comparisons of exact Δ-rank and period.

```js
function rank(a){let b=a.slice(),h=0;while(b.some(Boolean)){b=b.map((x,i)=>x^b[(i+1)%b.length]);h++;}return h;}
let cases=0;
for(let P of [1,2,4,8])for(let mask=1;mask<1<<P;mask++)for(let r=1;r<=12;r++){
 const y=Array.from({length:P},(_,t)=>mask>>t&1),a=rank(y),L=2**Math.ceil(Math.log2(a+r));
 for(let choice=0;choice<4;choice++){
  const c=Array.from({length:r},(_,i)=>((choice*(i+1))>>1)&1),x=[];
  for(let t=0;t<2*L;t++){x.push(c[0]);const f=c.map((v,j)=>v^(j+1<r?c[j+1]:y[t%P]));f.forEach((v,j)=>c[j]=v);}
  if(x.slice(L).some((v,i)=>v!==x[i])||rank(x.slice(0,L))!==a+r)throw Error([P,mask,r,choice]);cases++;
 }
}
console.log(cases);
```
