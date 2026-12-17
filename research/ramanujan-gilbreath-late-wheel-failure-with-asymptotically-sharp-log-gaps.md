# Late fixed-wheel Gilbreath failures with gaps asymptotic to log n

**PROVED, synthetic countermodel.** For either fixed wheel Q=105 or 1155, retain the exact prime prefix through 19,999,999. There are composite-bearing continuations whose first Gilbreath failure is arbitrarily late, with the following two common asymptotics (natural logarithms):
```
a_n = n log n + n log log n + O_Q(n sqrt(log log n)),
(a_(n+1)−a_n)/log n = 1 + o_Q(1).
```
The constants and convergence are uniform over the family of delayed one-pulse continuations. In particular the failing gap itself can be less than (1+epsilon)log n for any fixed epsilon>0, by taking the delay large enough. This extends [the first-order density and O(log n) countermodel](https://github.com/eliottcassidy2000/math/blob/3caa9ee8bbc2c8be3969ee6bb85dd8f68ab4947a/research/gilbreath-late-wheel-failure-with-prime-asymptotic-and-log-gaps.md): the pulse no longer needs a fixed large factor in the log-gap bound.

## Long ramps have only two boundary charges

Use the verified [prime-to-plateau seam](https://github.com/eliottcassidy2000/math/blob/5774075131495c2a25d0546d7f26347df865a1b6/research/gilbreath-prime2-arbitrarily-late-wheel-failure-after-primes-through-20-million.md), with binary depth R=161 or 2249, plateau half-gap Q and candidate residue 17 mod 2Q. At a half-gap that is a multiple of Q, raise the half-gap by one for J=Q times 2^e steps. The ramp is safe for the same reason as the shorter one: its i-th candidate is 17+i(i+1) mod Q, and −67 is a nonsquare at each odd factor of Q. As J is a multiple of Q, the final candidate again has residue 17 mod 2Q and the new plateau half-gap is again a multiple of Q.

At first difference the ramp is an interval of J ones and nothing more. At depth R the interior of this interval is gone: when a length-R window of the first-difference tape is wholly inside or wholly outside, its first fold is already zero. Put the first rising half-gap at 2^m+R. The remaining support is then contained in the two address sets
```
2^m + a,       2^m + J + a,       0 <= a < R .
```
Only these ends matter. Their bit counts are bounded by 1+popcount(Q)+max_{a<R}popcount(a) (binary addition cannot increase the sum of bit counts). Neither the number of such sites nor the bound depends on e. This uses the [older binary submask accounting](https://github.com/eliottcassidy2000/math/commit/e902889af448c3e84dd6b3887a47cc4b0d78702b) with the *two ends* of the long ramp rather than charging its entire support at the first folded row. The ramp windows are disjoint if the ramp start exponents are far apart.

## Choose the growth and place the failure

For ramp j≥1 take J_j=Q times 2^e_j, where e_j=floor(log_2(log(j+2))/2). Let H_j=Q+sum_(i≤j) J_i be the eventual plateau half-gap. Start the ramp at dyadic exponent
```
m_j = M + ceil((2H_j − log(2H_j))/log 2),
```
with M a fixed large enough integer clearing the old seam. Then the ramps fit well apart: m_(j+1)−m_j tends to infinity, and all J_j are subexponential in m_j. One may enlarge M to ensure this for the early ramps too. The ordinary background gap at index n is uniformly
```
log n + log log n + O_Q(sqrt(log log n)).
```
Indeed, at each ramp's first address the expression log n+log log n differs from 2H_j by O_Q(1), by substitution in the formula for m_j. Between two starts this expression is increasing, and its two endpoint values differ by 2J_(j+1)+O_Q(1). The gap also remains between the corresponding plateau heights, apart from the previous plateau at ramp start, which costs just another 2J_j. Here J_j=O_Q(sqrt(log(j+2))) and log j is of order log log n. Summing the gaps proves the asserted two-term density. Until the pulse all leading entries remain one: the old finite seam is unchanged and the full new row R stays binary, with the same leading entry as before.

For any sufficiently large j take the old endpoint with half-gap index n=2^(m_j+1)−1+R. It lies well inside the plateau after ramp j and before the next ramp. The old right-edge sum S has top contribution H_j, no other shallow contributions, and deep contribution at most C_0+C_1 j. To see the latter use the same Pascal line calculation as in the shorter-ramp proof: at this endpoint each active row-R site at t<2^(m_j+1) can feed at most 2^popcount(t) controls. The finite seam costs C_0 and each ramp costs at most a fixed C_1 by the two boundary windows. Thus S≤H_j+o(H_j), since J_j tends to infinity and j/H_j tends to zero. Also S≥H_j.

Use as pulse the least multiple b of Q greater than S+1. This keeps the wheel phase and gives normalized apex b−S≥2, because all folds on the pulse branch subtract. Consequently this is the first failing append. Its ordinary gap 2b obeys 2b=(1+o(1))log n, since H_j is the background half-gap and b≤S+Q+1. After this append return to the original gap schedule (not to the original sites). This translates all later candidates by a multiple of 2Q, and the translation is O(log n) relative to the pulse index. It is uniformly absorbed in the density bound for all later indices. The pulse ratio tends to one along all chosen delays, so a single sufficiently large index bound works uniformly in the family.

No statement about consecutive-prime realizability follows. The next genuinely arithmetic test is to identify a distribution feature beyond fixed-wheel avoidance, the first two terms of prime density, and even asymptotically mean-size gaps everywhere.

## Finite mechanism replay (JavaScript)

Checks the wheel and the two-end support for both original depths on several actual ramp lengths. All integer folding above depth one in these ramp windows is XOR, since every entry is binary already.

```js
const pc=x=>x.toString(2).replace(/0/g,"").length;
for(const [Q,R] of [[105,161],[1155,2249]])for(let e=0;e<=5;e++){
  const J=Q*2**e;
  for(let i=0;i<=J;i++){
    const r=(17+i*(i+1))%Q;
    if([3,5,7,11].filter(p=>Q%p===0).some(p=>r%p===0))throw Error("wheel");
  }
  if(J%Q||J*(J+1)%(2*Q))throw Error("reset");
  const E=new Uint8Array(2*R+J+1);
  E.fill(1,R,R+J);
  for(let d=1;d<R;d++)for(let i=0;i<E.length-d;i++)E[i]^=E[i+1];
  const base=2**Math.ceil(Math.log2(2*R+J+1));
  const bound=1+pc(Q)+Math.ceil(Math.log2(R+1));
  for(let i=0;i<=R+J+1;i++)if(E[i]){
    if(!((i>=1&&i<=R)||(i>=J+1&&i<=J+R)))throw Error("interior survived");
    if(pc(base+i-1)>bound)throw Error("address charge");
  }
}
```
