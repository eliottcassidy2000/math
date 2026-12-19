# Real consecutive-prime Gilbreath gates at gap caps 8 and 10

This extends [Littlewood's cap-six prime gate](https://github.com/eliottcassidy2000/math/blob/5cff71836d26a66dc656e65fb93bf61388ea1f9a/research/littlewood-gilbreath-cap-three-pascal-carry-and-prime-gate.md), using the [all-parity cap-three saturation](https://github.com/eliottcassidy2000/abstract-structures/blob/3cce6e1c9d40a2bf4a1d42cb92ec591a7d5acc30/abstract-concepts/gilbreath-cap-three-all-parity-fibers-exact-degree.md) and the [integer decimation/endpoint distinction](https://github.com/eliottcassidy2000/math/blob/ee8f146be057660ac0b875f7a88c769a1aedba5f/research/cauchy-gilbreath-first-dyadic-endpoint-failure.md). The results below apply to genuine prime windows; they do not resolve the origin wall with unbounded gaps.

Let a_i be the half-gaps, D adjacent absolute difference, and n the width of the half-gap word. All prime labels are greater than 3. A basic arithmetic rule is that two successive a_i may not be equal modulo 3 in a nonzero class: the three prime labels would cover all three residues. In particular a repeated 1 or repeated 5 is impossible.

A useful elementary saturation lemma: if a row takes values in [0,B] and a later apex is B, then every input in its ancestor interval was 0 or B. A difference B requires inputs 0 and B; a difference 0 or B adjacent to a known endpoint in {0,B} forces the next endpoint into the same set. Induct backward.

## Cap eight

For a_i in {1,2,3,4}, the only way the first difference could be 3 is the neighboring half-gap pair 1 and 4. That is forbidden modulo 3. Thus after one round the row is capped by 2. At any width n≥2, an apex 2 requires every first difference even by saturation, so the whole input has one parity.

- If the half-gaps are in {1,3}, the apex is twice the Pascal XOR of the binary tags [a_i=3] (subtracting the uniform baseline at the first fold).
- If they are in {2,4}, the half-gaps alternate, since neither may repeat by the mod-3 rule. The first difference row is constant 2; the apex vanishes for n≥3. At n=2 the prime pair of gaps 4 and 8 is a genuine hot case, for example 397,401,409.
- In a mixed-parity window, the apex equals its Rule 90 parity bit, because it cannot be 2.

Thus ordinary gap 8 supplies no new hot mechanism from width three onward. By [Hardy's exact cap-six classification](https://github.com/eliottcassidy2000/math/blob/1d536d2b5d6a85829aa830228aef24871ed03ea5/research/hardy-gilbreath-cap-six-eight-hot-prime-words.md), every cap-eight window starting above 5 with at least five gaps has half-gap apex 0 or 1. Four gaps is sharp, inherited from cap six.

## Cap ten

For a_i in {1,2,3,4,5}, a first difference 3 is again impossible: its pairs are 1 and 4, or 2 and 5. A second difference 4 would require a first difference 4 beside a zero. The 4 is the pair 1 and 5; the neighboring zero would repeat 1 or 5, which is forbidden. Hence the second row is capped by 3.

For n≥3 the apex is 3 **if and only if** every first difference is 1 or 4 and the Pascal XOR of [first difference = 4] is 1. For necessity the whole second row must be 0 or 3 by saturation, so the first row is in one residue class mod 3; it lies in {0,1,2,4}, and only the class {1,4} can yield difference 3. For sufficiency use b=1+3x on that first row: the next fold makes 3 times the binary adjacent XOR row on x, and all remaining rows follow the same scaled XOR.

Example: the consecutive primes 181,191,193,197 have half-gaps (5,1,2), first differences (4,1), and apex 3. The sieve replay also finds a width-11 example beginning at 21557 and ending at 21617. This is a joint restriction from neighboring prime labels, not a probabilistic gap estimate.

## An unconditional length cutoff for the hot cap-ten mechanism

If the primes are all above 11, a word capable of apex 3 has at most **41 half-gaps**, even without requiring that the selected primes be consecutive. Work modulo M=3·5·7·11=1155 and represent a prime p by p/2 in this odd wheel. Use a state (r,a), where r is the endpoint and a∈{1,…,5} the last half-gap, and require r,r−a units. The next state is (r+b,b) when r+b is a unit and |a−b| is 1 or 4. This finite graph has no directed cycle and longest directed path **41 vertices**; each vertex represents one half-gap. The exact small certificate is below. Including 13 and 17 lowers the bound to 32 for starts above 17. The graph does not test primality, so its longest paths need not be achieved.

```js
function wheel(ps) {
  const M=ps.reduce((a,b)=>a*b,1), live=Array.from({length:M},(_,n)=>ps.every(p=>n%p));
  const memo=new Int16Array(M*6);
  function walk(r,a) {
    const i=6*r+a;
    if(memo[i]===-1) throw Error("cycle");
    if(memo[i]) return memo[i];
    memo[i]=-1;
    let L=1;
    for(let b=1;b<=5;b++)
      if((Math.abs(a-b)===1 || Math.abs(a-b)===4) && live[(r+b)%M])
        L=Math.max(L,1+walk((r+b)%M,b));
    return memo[i]=L;
  }
  let L=0;
  for(let r=0;r<M;r++) if(live[r])
    for(let a=1;a<=5;a++) if(live[(r-a+M)%M]) L=Math.max(L,walk(r,a));
  return L;
}
if(wheel([3,5,7,11])!==41 || wheel([3,5,7,11,13,17])!==32)
  throw Error("unexpected cutoff");
```

An independent exact prime scan below 200,000 checked 9,118 in-range cap-ten windows of width at least three and confirmed the first- and second-row caps and the height-three gate. The finite wheel cutoff is universal under its stated small-gap assumptions, not extrapolated from that prime scan. Even height 2 at cap ten and unbounded prime gaps are not excluded by this theorem.
