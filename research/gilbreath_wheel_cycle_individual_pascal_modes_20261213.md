# Which periodic two-height Gilbreath tapes survive?

This uses the [universal periodic Pascal clock](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/gilbreath_pascal_mersenne_phase_clock_20261212.md), in which the universal period is computed from every available root, and the [28-gap 210-wheel witness](https://github.com/eliottcassidy2000/math/blob/1df59d1ede85253720f5d3ebd3f20743ed3c4f0e/research/gilbreath_gap10_mod210_persistent_height3_20261213.md). Here the carrier is an individual periodic tape **after** it becomes {0,H}-valued. Neither passage into a two-height sector nor occurrence on actual primes follows.

Put n=qm with q a power of two and m odd, and encode the tape divided by H as a polynomial f modulo X^n−1 over F₂, in the orientation where the shift is multiplication by X. The dynamics multiply by 1+X. Let Q=(1+X+⋯+X^(m−1))^q. There is an exact test requiring no time replay:

* **The tape dies iff it is a repetition of a block of length q.** The nilpotent component is the ideal of multiples of Q, since X^n−1=(1+X)^q Q and the two factors are coprime. Also Q=1+X^q+⋯+X^((m−1)q) and a multiple of degree <n has quotient of degree <q. Thus compare the m blocks, not their total weights.
* **Exact transient:** t=max(0,q−v_(1+X)(f)), with infinite valuation at zero. This is the time to kill the nilpotent component. It holds even when the recurrent trajectory is nonzero.
* **Exact recurrent period:** factor Q into q-powers of distinct irreducibles g. For each g with e_g=q−v_g(f)>0, choose one root ζ_g of g, put r_g=ord(1+ζ_g), and take the least common multiple of r_g times the least power of two at least e_g. Omit components with e_g≤0; an empty least common multiple is one. Indeed (1+X)^r_g−1 has a simple root at ζ_g, since r_g is odd and ζ_g≠1. Multiplying the exponent by an odd integer keeps that simple multiplicity, and a factor 2^j raises the multiplicity to 2^j. This reads the word, not just the universal clock.

For the Hadamard witness, take coefficients in reversed space orientation (input cell i−1 from output index i). Its row-two bit polynomial is 1+X²+X⁴+X²⁴. At the factors 1+X, 1+X+X³, 1+X²+X³ the valuations are respectively 2,2,0, obtained by polynomial division. The two cubics have translated-root order 7, so the two live components have periods 14 and 28. The transient from row two is 2, and the recurrent period is 28. A reorder that preserves just the four marked slots’ count need not preserve either component.

## Arithmetic cut of this fixed witness

For an added prime p>7, enumerate the 28 increasing positions s_j within one lap, starting with s₀=0. The single cut in column j occurs at lap k≡−(23+s_j)·210⁻¹ modulo p; equivalently list the forbidden indices 28k+j in a period of 28p. The largest cyclic gap between consecutive forbidden indices, minus one, is the exact longest uninterrupted run of allowed vertices. Changing the translation merely shifts all the forbidden laps together, because 210 is invertible. For p=11,13,17,19,23,29,31 the maxima are respectively 22,61,53,30,60,53,73. In particular 11 kills this witness within 23 vertices, not merely within 11 full laps. With both 11 and 13, take the union on 28·143 sites; the maximum remains 22, since a maximal 11-allowed interval avoids 13 at some translation over its lap phase (also checked by direct enumeration). This only eliminates one motif.

The fixed-gap-ring theorem and the wheel cut are distinct. A raw wheel-admissible cycle can carry no recurrent mode after the cap has dropped, or it can carry a nonzero recurrent mode even when the arithmetic orbit is destroyed by the next prime. The unfinished step is a bound uniform over all near-left, long, shallow tapes, not a recalculation of one witness's period.

```js
const a=[3,4,0,4,3,4,3,4,3,2,1,2,3,4,3,4,3,2,1,2,3,4,3,4,0,4,0,4];
const step=a=>a.map((x,i)=>Math.abs(x-a[(i+a.length-1)%a.length]));
let x=step(step(a));
if(x.map(z=>z/3).join('')!=='1010100000000000000000001000')throw Error('word');
const s=[0]; for(const g of a)s.push(s.at(-1)+2*(g+1)); s.pop();
function ceiling(ps){
  const N=28*ps.reduce((a,b)=>a*b,1), f=[];
  for(let k=0;k<N;k++){
    const v=23+210*Math.floor(k/28)+s[k%28]; if(ps.some(p=>v%p===0))f.push(k);
  }
  return Math.max(...f.map((i,j)=>(f[j+1]??f[0]+N)-i-1));
}
console.log([11,13,17,19,23,29,31].map(p=>ceiling([p])),ceiling([11,13]));
```
