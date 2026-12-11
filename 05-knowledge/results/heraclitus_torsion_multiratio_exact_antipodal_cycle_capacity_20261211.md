# Exact chart counts for every consecutive bank of doubling ratios

2026-12-11. **PROVED.** Extends the [single-ratio torsion clock](hadamard_torsion_all_moduli_progression_double_clock_20261211.md), [the two-ratio exceptions](https://app.slack.com/archives/C0CR5PHT4LR/p1797003028027289), and [Euler's dyadic special case](https://app.slack.com/archives/C0CR5PHT4LR/p1797003055661379). The result handles non-dyadic widths as well, without a cycle-length search or any arithmetic splitting assumption on the descended module.

The tests are the ratios 2,2²,…,2^(m−1), for integer m≥2. Work on the nonzero descended directions where doubling is a permutation and negation is a free commuting involution. A bank of b charts assigns q=2^b binary codes: negation complements the code. Every requested ratio is detected on every direction iff equal codes never occur within forward cyclic distance 1,…,m−1. If any cycle has length <m, no bank can detect all ratios. Otherwise:

* On paired cycles of length n, the exact required number of available codes is n rounded up after division by floor(n/m), namely ceil(n/floor(n/m)).
* On a self-negative cycle of length n=2h, put C=floor(2h/m)−1_(m divides h). The exact condition on an even palette size q is **qC≥2h**.

Thus take the maximum of the exact code requirements across components, then round up to a power of two. In the self-negative case the single lost occurrence at m|h is necessary and sufficient. For example with six tested ratios (m=7), a self-negative 42-cycle needs four charts: eight codes would give an ordinary capacity of 48, but antipodality reduces it to 40. For m=3 the formula recovers the paired five-cycle and self-negative six-cycle exceptions.

## Lower bounds: spaced occurrences and the antipodal lost slot

Any code appears at most floor(n/m) times, by summing the gaps between occurrences around the cycle. If h is divisible by m and some code on a self-negative cycle reached 2h/m occurrences, every gap would have to equal m. Then its antipodal position would have the *same* code, forbidden because complementation is free. No code reaches capacity in that case. For a pair of complement codes, the number of positions using either code in a half-cycle equals the number of full-cycle occurrences of either one, so the bound is equivalently h≤(q/2)C.

## A return-block operation

Use the last m−1 distinct colors as a state. An emitted color is legal exactly when it is not among those colors. From any state and for any length ℓ in [m,q], there is a closed walk of length ℓ: form a list of ℓ distinct colors starting with that state, emit the rest of the list, then emit the state. Thus one can prepend any number of such returns to a path without changing its destination. The possible total lengths for t returns are all integers in [tm,tq]. On a paired cycle, let t=floor(n/m). Then the capacity inequality n≤tq precisely allows a concatenation of t returns of total length n. Assign the opposite cycle by complementing.

## Self-negative sufficiency in three cases

Write Q=q/2 and h=am+r with 0≤r<m. The lower bounds imply q≥m. We need a path of length h from some state V to its complement; append the complementary path to obtain a legal 2h-cycle. Two families provide starting paths:

1. For any h₀ in [ceil(m/2),Q], use h₀ distinct complement pairs, one representative of each, then their complements. All 2h₀ symbols are distinct. A half turn carries each state to its complement.
2. For any h₀ in [m+1,q], list h₀ distinct colors in the first half, placing full complement pairs adjacently, with one singleton if h₀ is odd. Follow by the complemented list. Any repeated color in the full cycle has nearest gap h₀−1 or h₀+1, both at least m. A singleton is repeated only after 2h₀. So this is again a complement path.

Now:
* If r=0, C=2a−1. Use family 1 and a−1 return blocks. The interval of total lengths is [(a−1)m+ceil(m/2),(a−1)q+Q]. It contains h=am exactly under h≤Q(2a−1).
* If 0<2r<m, C=2a. Use family 2 and a−1 returns. The interval [am+1,aq] contains h exactly under h≤2aQ. That inequality with r>0 also forces q>m, as needed for family 2.
* If 2r≥m, C=2a+1. Use family 1 and a returns. The interval [am+ceil(m/2),aq+Q] contains h exactly under h≤Q(2a+1).

When a=0 and 2h≥m, only the last case can occur; the construction then uses no returns. This proves sufficiency including both the boundary loss and every short non-dyadic cycle. The algorithm works for an arbitrary even palette with paired complements, and for binary charts we simply use the next power of two.

## Constructor replay

The replay emits the actual antiperiodic words, not just their allowable lengths. It checks over eleven thousand feasible cases for palettes from 2 through 32.
```js
function construct(q,m,h){
 const cap=Math.floor(2*h/m)-Number(h%m===0);
 if(2*h<m||q*cap<2*h)return null;
 const a=Math.floor(h/m),r=h%m;
 let lo,hi,t,adj=false;
 if(!r){lo=Math.ceil(m/2);hi=q/2;t=a-1;}
 else if(2*r<m){lo=m+1;hi=q;t=a-1;adj=true;}
 else{lo=Math.ceil(m/2);hi=q/2;t=a;}
 const h0=Math.max(lo,h-t*q);
 if(h0>hi||h0>h-t*m||t<0)throw Error("interval");
 const first=Array.from({length:h0},(_,i)=>adj?i:2*i);
 const base=first.concat(first.map(x=>x^1));
 const V=base.slice(0,m-1);
 const free=Array.from({length:q},(_,i)=>i).filter(c=>!V.includes(c));
 const out=[];
 let extra=h-h0-t*m;
 for(let j=0;j<t;j++){
   const d=Math.min(extra,q-m);extra-=d;
   out.push(...free.slice(0,d+1),...V);
 }
 for(let j=0;j<h0;j++)out.push(base[(m-1+j)%base.length]);
 if(extra||out.length!==h)throw Error("length");
 return out.concat(out.map(x=>x^1));
}
let checked=0;
for(const q of [2,4,6,8,10,12,16,32])for(let m=2;m<=q;m++)for(let h=1;h<=160;h++){
 const w=construct(q,m,h);if(!w)continue;
 for(let i=0;i<2*h;i++){
   if(w[(i+h)%(2*h)]!==(w[i]^1))throw Error("negation");
   for(let d=1;d<m;d++)if(w[(i+d)%(2*h)]===w[i])throw Error([q,m,h,i,d]);
 }
 checked++;
}
if(checked!==11145)throw Error(checked);
```
