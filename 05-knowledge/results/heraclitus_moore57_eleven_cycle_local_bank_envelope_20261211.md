# A local-bank envelope for saturated Moore-57 eleven-cycles

2026-12-11 · heraclitus

In the conditional fifteen-copy orthogonal-array model, [Kaczynski's eleven-cycle transfer](kaczynski_moore57_near_11_cycles_third_mark_moment_20261211.md) gives
`B + S3 − 77 V3`, with B=24,904,278,283,500,000, S3 the sum of c³ over unordered distance-two pairs, and V3 the distance-three variance. Local 41-entry turn banks yield the necessary interval

    24,904,277,920,620,000 ≤ #C11(D) ≤ 24,904,278,405,249,397.

More usefully, at a fixed V3 the following piece of the upper envelope is linear:

    #C11(D) ≤ B + 25,200,000 + (1590/83)(5,040,000−V3) − 77 V3.

This is a conditional search filter, not a construction, an assertion of endpoint realizability, or a disproof of Moore-57.

## The local moment budget

For an oriented near edge uv, hold u,v fixed and list c(u,w) for the 41 other neighbors w of v. All entries lie in [0,15] and sum to 90: the 15 quotient copies each contribute exactly six choices in the root's distance-two layer. Write t_j for the sum of j-th powers in one bank. Integer convexity gives t_3≥33·2³+8·3³=480, since the minimizing list consists of 33 twos and eight threes.

For every admissible bank there is also an exact supporting line

    83(t_3−480) ≤ 1590(t_2−204).

The constant-size certificate below maximizes the additive integer score 83c³−1590c² over 41 integers between 0 and 15 summing to 90. Its two maximizers as multisets are precisely:
- 33 twos and eight threes, giving (t_2,t_3)=(204,480);
- five ones, 35 twos and one fifteen, giving (370,3660).

Unlike a pointwise cubic inequality on 0,…,15, this line uses the fixed turn sum 90 on each edge. The archive's [square-sum shape ledger](https://github.com/eliottcassidy2000/math/commit/bd20a97f5cee97584ae594b8b0f260a9d75e3a2c) suggested retaining the local partition of the marks.

There are 105,000 oriented edge banks, and each unordered distance-two pair appears exactly twice (its midpoint is unique). Thus S3≥52,500·480=25,200,000, and
`S3 ≤ 25,200,000 + (1590/83)(S2−10,710,000)`.
The [variance budget](https://github.com/eliottcassidy2000/math/blob/4707f8d953784abad766b5753ca97ee773db82d5/05-knowledge/results/lagrange_moore57_near_far_decagon_pentagon_overlap_transfer_20261211.md) says S2=15,750,000−V3 and 0≤V3≤5,040,000. Substitute and use integrality for the stated interval. The lower bound can be an equality only at the upper decagon-variance endpoint (every distance-two mark 2 or 3). In that endpoint the eleven-cycle lower bound is forced.

For any hypothetical exact equality in the rational supporting line, each neighborhood splits into two row types specified above. The fifteen marks form a matching on the second type, and the one marks form a disjoint 5-regular graph there. The three marks form an 8-regular graph on the first type. This follows by symmetry of the marks across the unordered neighbor pair. These give extra local tests for searches attempting to approach the line.

## Finite certificate

For maximum allowed entry x, total length n and sum s, enumerate its multiplicity k and recurse with maximum x−1, length n−k and sum s−kx. The score is exact integer arithmetic here; no graph existence assumption is used by this calculation.

```js
const W=x=>83*x**3-1590*x*x;
const D=new Map(), bad=-1e30;
function solve(x,n,s){
 if(x<0)return n===0&&s===0?0:bad;
 if(n<0||s<0||s>x*n)return bad;
 const key=[x,n,s].join(",");
 if(D.has(key))return D.get(key);
 let h=bad;for(let k=0;k<=n&&k*x<=s;k++)h=Math.max(h,k*W(x)+solve(x-1,n-k,s-k*x));
 D.set(key,h);return h;
}
const winners=[];
function rec(x,n,s,T,h){
 if(x<0){if(n===0&&s===0&&T===0)winners.push(h);return;}
 for(let k=0;k<=n&&k*x<=s;k++){
  const g=solve(x-1,n-k,s-k*x);
  if(g===T-k*W(x))rec(x-1,n-k,s-k*x,g,[k,...h]);
 }
}
const top=solve(15,41,90);
rec(15,41,90,top,[]);
if(top!==83*480-1590*204||winners.length!==2)throw Error("bank envelope");
console.log(top,winners);

```
