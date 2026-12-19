# The exact periodic center–mask lifting test for Rule 30

The [explicit alternating-center tori](https://github.com/eliottcassidy2000/math/blob/ce592d8eab4a7f04c531b7b0e99f4c437f34ac84/research/rule30-sparse-one-period-exclusions-and-alternating-density-tori.md) attain constant gaps 1, 2, and 4. The missing gap 3 is not merely absent at temporal period eight: **it has no whole-line time-periodic lift at any temporal multiple**. An arbitrary nonperiodic right half is a different question.

## One deterministic pair rather than all guesses of the hidden right bits

Let C_t be a given periodic center and let A_t=(1−C_t)R_t be the retained right bit; require A_t=0 at C_t=1. Suppose C,A have a common temporal period p. A whole-line time-periodic solution with this center and mask exists iff the p-bit pair

    (L,C),  L=rot(C) XOR C XOR A,

lies on a cycle of the finite map

    G(L,C)=(rot(L) XOR (L OR C), L).

Here rot is forward time by one. Indeed the center update forces the exact immediate left column L, without needing to know the right bits at C=1. The deterministic left recursion forces all farther left columns, hence their p-periodicity. If the given pair is on a cycle of G, the cycle extends it to a time-periodic whole-line solution; its right column automatically realizes the target mask by the center equation. For necessity even if a lift has a larger time period, every left column already has period p. The remaining columns of the periodic lift give an infinite predecessor chain in the finite larger-period column map, so the pair lies on a cycle there. Its forward orbit stays in the p-periodic columns, hence it lies on a cycle of the smaller map too. A nonperiodic right half is not covered by this necessity argument. What is unconditional in the transient case is that the entire left half becomes spatially periodic after finitely many columns, and cannot match the far-left zero boundary of the impulse.

For g=3 and p=8 the exact left pair is (254,170). Its orbit enters a seven-cycle after exactly nine applications and never returns. Since the pair (L,C) is determined by the period-eight center and mask, any longer temporal period of a hypothetical periodic lift gives the identical repeating columns on the left; it cannot turn the transient into a cycle. Therefore **there is no time-periodic whole-line lift at any temporal multiple**, strengthening the earlier period-eight search. For g=1,2,4 the reconstructed pairs themselves have cycle lengths 7,84,155 as before. These claims do not presume that a periodic observed center forces a periodic right half.

~~~js
function trace(g){
 const p=2*(g+1),M=(1<<p)-1;let C=0;
 for(let t=1;t<p;t+=2)C|=1<<t;
 let L=(M^1), seen=new Map(),j=0; // alternating C gives rot(C) XOR C = M
 for(;;){
  const k=(L<<p)|C;if(seen.has(k))return [seen.get(k),j-seen.get(k)];
  seen.set(k,j++);
  const Z=(((L>>>1)|(L<<(p-1)))^(L|C))&M; C=L;L=Z;
 }
}
if(JSON.stringify([1,2,3,4].map(trace))!=="[[0,7],[0,84],[9,7],[0,155]]")throw Error("trace");
~~~

In the actual singleton orbit, no periodic center can carry any eventually periodic mask, by the [moving left-edge inverse](https://github.com/eliottcassidy2000/abstract-structures/blob/550701d6703171fe11dd10df1cb0f21375eafa2f/abstract-concepts/rule30-masked-neighbor-and-stationary-run-deadlines.md). The new cycle test is instead about which periodically observed pairs can lift to a torus, distinguishing the open aperiodic-mask alternative from a periodic construction.