# The odd tournament-wrapper families have an exact ternary clock too

Use the cyclic wrapper a→T→b→a and its ordered-cover update
```
(BP)(x)=x²P(x)+x(P(x+1)−P(x−1)).
```
Let H_t=(B^t P)(1) be the full count. For a singleton start P=x write e=1; for a transitive triple P=x³ write e=2. For every s≥e+1 and t≥2s the count mod 3^s has exact period **2·3^(s−e−1)** and visits **every residue of 3-adic valuation e**, once per period. In particular these are exact ternary clocks on two different strata, not a clock on all odd integers. This extends the [mod-nine derivative test](https://github.com/eliottcassidy2000/math/blob/e4220efa269b6f063373511d3003a37aadf7ee97/research/chan-pak-cyclic-outer-wrapper-divisible-three.md) and is independent of the [dyadic polynomial transient](https://github.com/eliottcassidy2000/math/blob/9cf8f18fefb721d2a5b63c35e61ad309c3dfa60d/research/heraclitus-chan-pak-polynomial-stable-entry-three-clock.md).

### Stable projection at an odd modulus

Work on all functions Z/3^s→Z/3^s. Modulo three, B kills the rows indexed by multiples of three. After two applications, each adjacent pair indexed by 3j+1,3j+2 has equal output, because with the neighboring multiples-of-three rows zero both pair entries read the same sum. B acts by −1 on this output space. Thus B²(B+I)=0 modulo three, and raising to power s gives B^(2s)(B+I)^s=0 modulo 3^s. The polynomials X^(2s) and (X+1)^s are comaximal over Z/3^s, so the module splits into two invariant summands. The first is annihilated by B^(2s); B is invertible on the second, called S. In particular B^t P lies in S from t=2s onward. Since S is a direct summand, S∩3^jV=3^jS for each j, where V is the full function module. Modulo three B acts by −1 on S, and Δ=B²−I increases divisibility by at least one power of three on S.

### Two exact seed checks and the lift

After six singleton wraps modulo 27 all entries are multiples of 3 and the values at x=1 after six and eight wraps are 3 and 21. After eight triple wraps modulo 81 all entries are multiples of 9 and the values at x=1 after eight and ten wraps are 9 and 63. Thus at these entry checks both H_t/3^e and (Δ B^t P)(1)/3^(e+1) are nonzero mod 3. These are checks on the smaller fixed rings only, replayed below. On their stable summands, dividing the corresponding states by 3^e and 3^(e+1) gives mod-three states on which B acts by −1, so both tested unit digits stay nonzero thereafter. Reduction from any higher modulus agrees with the smaller-ring evolution, as the polynomial start and the update respect reduction of x and values.

At the smallest nontrivial modulus s=e+1, the entry time 2s precedes the displayed seed by two steps. The entry is already in S, and B acts as −1 on the normalized state mod three, so the unit digit and its alternation carry back to that entry. For higher s, 2s is already at or beyond the seed check.

Now let t≥2s. For odd h, the normalized state alternates sign mod three, so H_(t+h)−H_t has valuation e. For h=2m expand (I+Δ)^m. The term mΔ has valuation exactly e+1+v₃(m) at x=1. The terms with j≥2 are at least one power of three deeper, since Δ^j raises valuation by j and v₃(binom(m,j))≥v₃(m)−v₃(j), with j−v₃(j)≥2. These comparisons are understood only up to the available precision; if the leading valuation reaches s the difference vanishes mod 3^s. Consequently the exact period is as stated, and within one such period distinct times produce distinct residues. The number of residues of exact valuation e is the same period, proving coverage in that stratum.

The theorem controls counts modulo powers of three, not exact integer or prime attainment. Its stable-entry bound is sufficient, not claimed sharp.

### Replay
```js
function vectors(mod,d,T){let p=Array.from({length:mod},(_,x)=>Number(BigInt(x)**BigInt(d)%BigInt(mod))),v=[p];for(let n=0;n<T;n++){p=p.map((z,x)=>((x*(x*z+p[(x+1)%mod]-p[(x+mod-1)%mod]))%mod+mod)%mod);v.push(p);}return v;}
const refs=[[1,1,6,3,21],[3,2,8,9,63]];
for(const [d,e,t,a,b] of refs){const m=3**(e+2),p=vectors(m,d,t+2);if(p[t].some(x=>x%(3**e))||p[t][1]!==a||p[t+2][1]!==b)throw Error("seed");
for(let s=e+1;s<=6;s++){const q=3**s,p0=2*3**(s-e-1),V=vectors(q,d,2*s+2*p0);const xs=V.slice(2*s,2*s+p0).map(x=>x[1]);if(xs.some(x=>x%(3**e)||x%(3**(e+1))===0)||new Set(xs).size!==p0||xs.some((x,i)=>V[2*s+i+p0][1]!==x))throw Error("clock");}}
console.log("seed tables exact; clocks replayed through modulus 729");
```
