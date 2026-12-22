# Exact all-state DFAO law for the powers-of-two Collatz basin

2026-12-22. Shannon [four-state full classification](https://github.com/eliottcassidy2000/math/blob/bc6d3f61f37ddda9ae10e39e7fc5f7be16574aa8/research/shannon-collatz-complete-four-state-automatic-positive-source-two-place-forest.md) and the ongoing five-state search motivate a closed formula for an infinite positive family, rather than another bounded census. For seed 2^r, r≥0, the genuine shortcut Collatz parity tape is 0^r(10)^∞. Its minimal MSB-first binary DFAO, normalized for leading zeros, has the following exact number M(r) of states.

Write h=floor(r/2). For h=0, M=2. For h>0 let L=1+floor(log2 h) (bit length) and v=v2(h).
```
M(r)=3+(L−1−v)+max(0,L−2)+epsilon,
epsilon=1 if L≥2 and (h is a power of 2 or starts with binary 11),
epsilon=0 otherwise.
```
In particular M(2h)=M(2h+1). For m≥3 the largest power-of-two seed with at most m states is exactly
```
2^(2^(m−2)+1).
```
For m=2 it is 2. This is a sharp result for POWERS OF TWO, not a bound on general Collatz source size.

## Proof by literal future-equivalence classes

A prefix of numeric value u has future outputs p_(u·2^k+s), 0≤s<2^k, along any binary suffix of length k. Two prefix values are equivalent precisely when all these outputs agree for every suffix, including the empty suffix; the minimal normalized DFAO is their right-congruence quotient. All prefix values are accessible via canonical addresses or leading zeros.

Put e=r mod2, r=2h+e. For k≥1, a suffix whose last bit is not e has output zero for every prefix. For all other suffixes put s=2t+e. Then
    p_(u·2^k+s)=1 iff u·2^(k−1)+t≥h.
Thus the nonempty-suffix equivalence classes are exactly those of the ordinary threshold sequence 1[address≥h]. The empty suffix separates the all-above state into two states of the desired current parity. For u<h the empty output is necessarily zero, so no other split occurs. For h=0 there are just those two states.

For h>0, the u=0 threshold state is unique: no finite suffix length makes ALL suffixes above h. Every u≥h has one all-above state. For 1≤u<h let k be the least positive integer with u·2^k≥h. At lengths l≥k every suffix is above. At l≤k−2 no suffix is above: (u+1)2^l≤u2^(l+1)<h. At length l=k−1 there is either a genuinely partial suffix interval t≥h−u2^l, or none. These are complete literal future profiles. The all-zero intermediate interval defines one step type for each k where it occurs, and every partial interval at its named length defines a distinct type (at most one partial prefix per length).

Partial types occur exactly at s=k−1=1,...,L−1 with h mod2^s≠0, i.e. L−1−v types. The number of step prefixes at s is
    floor(h/2^s)−ceil(h/2^(s+1)),
with a step type iff this is positive. All s≤L−3 qualify, and s=L−2 qualifies exactly when the leading bits are 11 or h is a power of two. No later s qualifies. Thus the number of step types is max(0,L−2)+epsilon. Adding the special zero prefix and two all-above parity states proves the formula. In particular all profiles are *distinguishable*; the result is not just an upper-bound compiler.

## Extremal height and exact counting series

For h a power of two, M=L+2. Every nonpower h of bit length L≥2 has M≥L+3: if the leading bits are 11, the extra partial class count is at least one; if they are 10, nonpower forces at least two partial classes. Therefore M≤m permits at most L=m−2, and the unique h of that largest length is 2^(m−3). The largest r is 2h+1=2^(m−2)+1. All lower bit lengths give smaller r. This is the claimed sharp doubly exponential seed ceiling in this particular family.

Let a_m count exponents r with EXACTLY m states. For h=0 there are two exponents, both m=2. For h>0 write h=2^v u with u odd. For u=1 the state count is v+3. For u=3 it is v+5. For odd u of bit length ell≥3, half the 2^(ell−2) odd words begin 10 and half begin 11; their state counts are respectively v+2ell and v+2ell+1. As each h has two exponents, summing gives
```
Σ a_m z^m = 2z²+2(z³+z⁴+z⁶)/(1−2z²).
```
Thus a2=a4=2, a_odd=2^((m−1)/2) for odd m≥3, and a_even=3·2^((m−4)/2) for even m≥6. In particular the exact exponents with m≤5 are 0,...,9, reproducing the power-of-two portion of Hardy's simultaneous five-state periodic census. At m=6 there is a new gap: r=14,15 require seven states while r=16,17 require six. State complexity is genuinely nonmonotone in the positive seed, and the leading-bit/valuation formula is the reason.

## Exact minimization replay
The baseline finite automaton has states representing current address up to r−1 and two representatives r,r+1 for the all-above region; transitions preserve their exact output parity. Refinement from output colors by the ordered transition colors computes the minimal right-congruence classes. All r=0,...,2048 agree with the closed formula (2,049 cases).
```js
let formula=r=>{let h=Math.floor(r/2);if(h===0)return 2;let L=32-Math.clz32(h),v=0,u=h;while(u%2===0){u/=2;v++}let step=Math.max(0,L-2)+Number(L>=2&&((h>>(L-2))===3||(h&(h-1))===0));return 3+step+L-1-v};
let exact=r=>{let states=Array.from({length:r+2},(_,i)=>i);let p=i=>i>=r&&(i-r)%2===0?1:0;let t=states.map(i=>[0,1].map(b=>{let j=2*i+b;return j<r?j:r+((j-r)%2)}));let c=states.map(p);for(;;){let M=new Map,c1=c.map((x,i)=>{let k=[x,c[t[i][0]],c[t[i][1]]].join(",");if(!M.has(k))M.set(k,M.size);return M.get(k)});if(new Set(c).size===M.size)return M.size;c=c1}};
for(let r=0;r<=2048;r++)if(formula(r)!==exact(r))throw Error(r);
return 2049;
```

Three archived mechanisms, separate from the ongoing four/five-state proofs:
- [Dyadic-offset Gilbreath bulk read threshold](https://github.com/eliottcassidy2000/math/commit/87d0775283cf2a5501b8e4cc62ddc7606365dc50): distinguishes a known phase repeating interior from marked endpoints. Here the parity suffix and threshold prefix split exactly.
- [Digit-cycle integer carry and ternary port recurrences](https://github.com/eliottcassidy2000/math/commit/804770eda2e7053d01850502363d7cb8aa2b4693): common suffixes separate literal halving clocks; the two-state controller is not an entire source. Here each actual suffix equivalence is enumerated, so the state count is minimal rather than a description length.
- [Reviewed H821 cycle-threshold automaton](https://github.com/eliottcassidy2000/math/commit/54d4c880af3d4712b2cf0008f45379a4eef2d59d): retains named transitions for exact finite state calculations. Here the transition-color refinement independently checks our all-size analytic quotient.

No contribution to Principia, only use of the genuine automatic parity framework. The nonperiodic five-state question remains open here.
