# Complete fixed-I Vieta 3/4/6 clocks and iterated-log dyadic hit budget per terminal

22 December 2026. Extends [Parmenides's exact three-phase metric](https://github.com/eliottcassidy2000/math/blob/9bb9f5f2af158fbcba88e9df18996664c83ec8ad/research/fermat-mersenne-negative-basin-unique-dyadic-index.md) and [six-phase fixed-I board](https://github.com/eliottcassidy2000/math/blob/297d80baf8d1818edb48040255efde7038f2a1f8/research/fermat-fixed-i-shifted-six-phase-dyadic-census.md), plus the [effective negative-rung height ceiling](https://github.com/eliottcassidy2000/math/blob/707e4aa47bce0d40b24734d14da9b27232b85686/research/erdos-fermat-fixed-coefficient-eventual-coprimality-sunit-negative-height.md).

**New results.** Complete the missing EVEN I phase clock, including exact four-line board counts. The three cases admit a single uniform actual-integer repulsion argument: every negative terminal contributes only O(1+log* log b) distinct dyadic values, with explicit phase-by-phase exponential gaps. This is far smaller in practical parameters than the absolute ESS count per terminal, though the latter is asymptotically independent of b. Neither bound says the actual integer hits exist.

## 1. Even-I metric and exact four-line axis census

Take integer I even and nonzero (in Vieta basins I>=4). Let d=v2(I)≥1, H(x,y)=(y,Iy−x−1). The first coordinate of its fourth iterate is
```
w4 = (1−I²)x+(I³−2I)y−I²−I.
w4−x = I[(I²−2)y−Ix−I−1].
```
The bracket is always odd. Write H^4(v)=Mv+t; the linear part M differs from identity by a multiple of 2^(d+1), since its entries off identity are ±(I³−2I),−I²,I⁴−3I². Both coordinates of H^4(v)−v have exact valuation d. Therefore for every nonzero integer n the increment H^(4n)(v)−v has both coordinate valuations d+v2(n): sum powers of M, with M≡Id mod2^(d+1); exact doubling follows from M^(2^j)+Id≡2 Id modulo4, and odd-multiple iteration preserves the nonzero reduced direction. Negative n follows by applying the formula at its starting endpoint. This gives the exact identity for ALL phases and starting pairs
```
v2(w_(r+4k)−w_(r+4l)) = d+v2(k−l), k!=l.
```
The normalized index map is a bijective isometry on Z_2 by finite residue permutations. Mod2, H has period4 on all four ordered pairs (no shorter return). The entire pair period at precision 2^s is exactly 4*2^max(0,s−d).

At depth s put M0=2^min(s,d). Mod M0 the four coordinate phases are x,y,−x−1,−y−1, since I vanishes. The four possible zero lines x=0,−1 and y=0,−1 are distinct (M0≥2), have four pair intersections, and no triple intersections. The higher isometry implies all higher lifts of such a pair hit an actual congruence zero in exactly the same admissible phase classes. Thus the number of starting ordered pairs mod2^s permitting at least one zero is
```
(4M0−4)(2^s/M0)^2,
```
and precisely 4(2^s/M0)^2 admit two phases, none admit three. The limiting fraction is (4*2^d−4)/4^d. This is the literal four-phase analogue of the two odd-I boards, not a distribution of actual terminal coefficients.

The replay checked 72 whole finite boards through 256×256 and 216,000 intra-phase differences. All exact.

## 2. Unified high-precision double-phase condition inside a negative basin

For convenience let T be the base phase clock and e the valuation exponent of its index metric:
```
I=−1 mod4 : T=3, e=v2(I+1)
I even    : T=4, e=v2(I)
I=1 mod4  : T=6, e=v2(I−1)+1.
```
The odd cases use the two cited exact proofs. With M=2^e, and assuming at least one coherent zero phase, rotate that phase to x=0 mod M. In negative basin x²+y²−Ixy+x+y=−h this gives y(y+1)=−h mod M. In the three-phase case the other zero occurs exactly if y=0 or−1; the fixed-I board itself has 3 lines, union 3M−3 and three double intersections (none triple). For the four-phase case this is likewise exactly y=0 or−1. Both cases therefore have two coherent phases iff h=0 mod M, otherwise exactly one.

For the six-phase case put z=I−1 mod M=M/2. From the six-line census the other zero at x=0 occurs exactly when y=0,−1,z−2,z+1. The first two give h=0, the second two give h=z−2 mod M. Conversely the quadratic polynomial y(y+1) has exactly two roots modulo each such right side (the derivative is odd and each of its two mod2 roots lifts uniquely). Thus the complete double-phase condition, at fixed I and assuming a coherent zero, is
```
h≡0 or h≡M/2−2 mod M (I=1 mod4).
```
This general formula includes but does not confuse the shifted-Mersenne specialization: there d=v2(I−1)=6+v2(h+2), so the second congruence is impossible since it would instead force v2(h+2)=d. The previous h=0 mod256 condition follows because h=0 mod M in that special chart implies d=7, M=256.

## 3. Actual integer dyadic hits repel exponentially in each *outward* phase

In a negative terminal orbit choose smaller-root pair x≥y≥1, reflected z≥x. The two directions away from the terminal are nondecreasing: whichever successive values satisfy A≥B≥1, the next C=I A−B−1≥(I−1)A−1≥A for I>=3. From A≥2, C≥(I−3/2)A≥(3/2)A. Thus on each outward tail after it reaches2, a dyadic coordinate 2^k increases strictly with index.

Take two actual positive dyadic values 2^k,2^k' in the SAME outward tail and the SAME phase modulo T, k<k', at indices j<j'. As k≥1, the terms are even and the stated metrics apply (including the two odd cases). Their difference has valuation exactly k, so
```
k = e+v2((j'−j)/T),
j'−j >= T*2^(k−e).
```
Multiplying the actual growth ratios gives
```
k'−k >= T*log_2(3/2)*2^(k−e) >= 2^(k−e).
```
For even I one may sharpen log_2(3/2) to log_2(I−2)≥1. Unlike an independent 2-adic index residue, this is a constraint on two actual integer hits. In particular if k<e, no second distinct dyadic exponent exists anywhere in that same phase (their difference valuation would violate k>=e); if one high hit exists, no low hit can occur in that phase.

Put K the known effective height ceiling for negative-rung exponents. On high phases, t=k−e≥0 must advance as t'≥t+2^t. Consequently a phase has at most 2+log*_2 K high dyadic values: after the first step t≥1, and every subsequent step at least exponentiates 2^t. There are at most two coherent high phases in every board case. There are at most four even phase classes overall (two even terms in each parity-3 return, or two in parity-4). The other even phases can have at most one lower hit each. Summing the two outward tails, and allowing w=1 at the terminal, gives the coarse explicit bound 4 log*_2 K+14 on the number of distinct exponents from a given negative terminal. (This is an upper bound with duplicates allowed, not an attained count.) Since K=O((log b)^2(1+log log b)) effectively, this is O(1+log* log b). More importantly, any pair of high hits requires an actual exponential index gap, not merely a large residue modulus. This can combine with small-prime pruning or a numerical archimedean height bound.

For clarity, log* is the number of iterations of log_2 needed to reach ≤1; use K≥2 if the height cutoff is smaller. ESS supplies an independent absolute constant bound per terminal; neither result implies the other is a uniformly smaller NUMERICAL bound over arbitrary b.

## 4. Exact even-I replay

```javascript
function v2(x){if(!x)return Infinity;let n=0;while(x%2===0){x/=2;n++}return n}
function test(I,t){let N=2**t,d=v2(I),M=2**Math.min(d,t),seen=new Uint8Array(N*N),axis=0,dbl=0,cycles=0;for(let s=0;s<N*N;s++){if(seen[s])continue;let v=s,cycle=[],p=[];do{seen[v]=1;cycle.push(v);let x=Math.floor(v/N),y=v%N;if(!x)p.push((cycle.length-1)%4);v=y*N+(((I*y-x-1)%N+N)%N)}while(v!==s);if(cycle.length!==4*2**Math.max(t-d,0))throw Error("period");let z=new Set(p).size;if(z){axis+=cycle.length;if(z===2)dbl+=cycle.length;if(z>2)throw Error("triple")}cycles++;}let expected=(4*M-4)*(N/M)**2,expected2=4*(N/M)**2;if(axis!==expected||dbl!==expected2)throw Error(JSON.stringify([I,t,axis,dbl,expected,expected2]));return [axis,dbl,cycles]}
function metric(){let checks=0;for(let I of [2,4,6,8,12,16,24,32,64])for(let x=0;x<20;x++)for(let y=0;y<10;y++){let d=v2(I),N=2**(d+10),seq=[x,y];for(let i=2;i<64;i++)seq.push(((I*seq[i-1]-seq[i-2]-1)%N+N)%N);for(let i=0;i<16;i++)for(let j=i+1;j<16;j++){let val=v2(seq[4*j]-seq[4*i]);if(val!==d+v2(j-i))throw Error("metric");checks++}}return checks}

console.log({boards:[2,4,6,8,12,16,24,32,64].flatMap(I=>Array.from({length:8},(_,i)=>test(I,i+1))).length,metric:metric()});
```

Three freshly opened historical routes:
- [August Berggren four-phase signed holonomy](https://github.com/eliottcassidy2000/math/commit/9afb6390d669d03fe33906f653e724da2757bb54): the actual four return labels survive even when tournament completion cannot preserve their symmetry; here the parity four-cycle is a literal affine state, not a rotation analogy.
- [June THM-491 LRC shell ramification and Pisano tower](https://github.com/eliottcassidy2000/math/commit/949daeda27524f68be071284efae429b3fb0035b): separates a base period from its exact repeated prime-power lift, just as the three/four/six clock is distinct from the higher dyadic precision.
- [September Gilbreath sea Fermat tower and size-four wall](https://github.com/eliottcassidy2000/math/commit/7abf395692b24a8fda0b9c4d099982bb894d3d91): a finite physical wall is not equivalent to the full dyadic pattern. Here the coherent congruence index is not an actual hit until the outward size and height constraints are imposed.

This adds real growth to the exact residue-metric register. It does not turn a surviving local index into an integer solution, nor settle higher Fermat primality.
