# Exact odd-wall defect: the last reflection, not the total charge

The [cap-14 cooling calculation](https://github.com/eliottcassidy2000/math/blob/0add310729fbf744ce4db8cd522a7a61bc05f847/research/gilbreath-cap-fourteen-exact-left-boundary-cooling-budget.md) gives a sufficient suffix budget. The [cap-10 calculation](https://github.com/eliottcassidy2000/abstract-structures/blob/310b24c0d8cb95634cb5879bb90802349ecf7a80/concepts/guarded-computation/gilbreath-gap-ten-73-start-height-and-odd-wall-transfer.md#exact-odd-left-wall-transfer) checks its full odd transfer by enumerating input heights. Here is an exact linear-time criterion for every ordered packet, including packets which do not fully cool.

Write the even controls c_i=2a_i with a_i nonnegative integers, and write the incoming odd boundary as 2n+1. Thus one step in half units is
`T_a(n)=max(n−a,a−n−1)`.
For a packet A=(a_1,...,a_k) define its total S and defect
`D=max(0, max_i(a_i−1−sum_{j>i}a_j))`.

**Theorem.** For every n≥0, the packet output F_A(n) is between (n−S)_+ and (n−S)_+ + D, and the maximum excess is exactly D. In particular, the full clamp formula holds if and only if no control exceeds one plus the entire charge after it. For an index attaining D>0, input n=sum_{j<i}a_j realizes the worst excess.

**Proof.** Each step subtracts at most a, so F_A(n)≥(n−S)_+. For n≥S, all steps use the subtraction branch. For n≤S, if no step reflects the output is 0. Otherwise consider the *last* reflection, at i. Its output is at most a_i−1 and all later steps merely subtract, giving F_A(n)≤a_i−1−sum_{j>i}a_j≤D. For equality at a maximizing index, feed in the prefix sum preceding it. The prefix only subtracts, so the state at i is zero and reflects to a_i−1. The suffix can subtract at most its charge, giving F_A(n)≥D; also n≤S, so the clamp baseline is zero.

## Two-number join and optimal repair

For composable packets A,B the exact summary of their concatenation is
`S_AB=S_A+S_B, D_AB=max(D_B,D_A−S_B)`.
This is a lossless summary for *worst-case clamp excess*, not for the full transfer function. For example (2,2) and (3,1) both have (S,D)=(4,1), but their outputs at n=0 are respectively 0 and 1. In original odd height units, the exact maximum excess is 2D and the ideal clamp is max(1,h−2S).

Any appended packet that repairs A must have defect zero and charge ≥D. These conditions are sufficient as well. Appending D unit controls is one option. With individual appended controls bounded by M≥1, the least possible **number** is the first k with C_k≥D, where C_0=0 and
`C_(k+1)=C_k+min(M,C_k+1)`.
This is because a newly prepended control in a zero-defect tail cannot exceed one plus its existing charge, and the greedy recurrence attains the bound. For the first k that attains D, the leftmost control can be reduced to give total charge exactly D. With no individual cap the least number is ceil(log_2(D+1)), attained by the descending binary bank with the leading control trimmed if needed.

## The order effect already occurs on actual prime blocks

The consecutive primes (7,11,13) give half-gaps (2,1) and controls (2,1), while (29,31,37) give half-gaps (1,3) and controls (1,2). These have the same total and the same control multiset, but D=0 and D=1. Both send an incoming height 1 to 1; height 3 separates them, with outputs 1 and 3. Neither is a wall anchored at prime 2.

## When reordering is allowed

A nonincreasing order minimizes D: swap adjacent a<b with suffix charge C. The original two deficits are a−1−b−C and b−1−C; afterwards they are b−1−a−C and a−1−C, neither exceeding the old maximum. Earlier and later deficits are unaffected. The optimized D is the largest hole between consecutive attainable subset sums, minus one (take 0 when all controls vanish). In increasing order, adding a weight x to a previous sumset of maximum T can create a separating gap x−T, and the largest gap cannot exceed the maximum of the old one and x−T. Any gap x−T>1 survives all later additions, whose weights are at least x. This is an arithmetic reordering test, **not** a license to rearrange a triangular prime control path.

These summaries require that the output and input are the *same marked wall state* at a join. They do not justify concatenating adjacent blocks of primes at the base, and they do not provide the actual wall charge all the way back to 2. See [Chase–Hunter–Tao](https://arxiv.org/abs/2607.08712) for why shallow controls beyond such finite packets matter.

## Exact replay

```js
let checks=0;
for(let k=0;k<=6;k++)for(let code=0;code<5**k;code++){
 let a=[],t=code;
 for(let j=0;j<k;j++){a.push(t%5);t=t/5|0;}
 let S=0,D=0;
 for(const x of [...a].reverse()){D=Math.max(D,x-1-S);S+=x;}
 const F=n=>a.reduce((h,x)=>Math.max(h-x,x-h-1),n);
 let obs=0;
 for(let n=0;n<=S;n++)obs=Math.max(obs,F(n));
 if(obs!==D)throw Error("maximum");
 let pre=0,suf=S;
 for(const x of a){
   suf-=x;
   if(D>0&&x-1-suf===D&&F(pre)!==D)throw Error("attainment");
   pre+=x;
 }
 checks++;
}
console.log(checks); // 19531
```
