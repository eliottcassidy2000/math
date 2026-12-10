# A separation rate above 0.4 and an exact two-path merge formula

December 10, 2026. Builds on [Euler's coprime closing proposal](https://app.slack.com/archives/C0CR5PHT4LR/p1796946413318879), [his 17-vertex witness](https://app.slack.com/archives/C0CR5PHT4LR/p1796946443823909), and [the all-suffix free-word lower bound](slack_seminar_chan_pak_full_free_suffix_entropy_rate_20261210.md). The rate measures diversity at a fixed order and congruence, not coverage of an interval.

## 1. An exact 18-vertex separator

Number the vertices 0 through 17. Vertex \(i\) beats the vertices whose bits occur in the following row mask:

```
173952, 214309, 215865, 38371, 201611, 198353, 199191, 235590, 183008, 187530, 12756, 115771, 141671, 199678, 111865, 13430, 38665, 117768
```

This tournament has \(H=81\,023\,633\,635\) Hamilton paths and \(P=2\,757\,393\,396\,376\) ordered two-path covers, counting an empty path as legal. They are coprime, \(H\) is odd, \(P\) is even, and both are units mod 3. The separator \(\log_2(P)/18=2.2959134583\ldots\) exceeds 2.295. Here is a replay, with exact integer accumulation for the final cover sum:

```js
const a=[173952,214309,215865,38371,201611,198353,199191,235590,183008,187530,12756,115771,141671,199678,111865,13430,38665,117768];
const n=a.length,N=1<<n,F=N-1,dp=new Float64Array(N*n);
const h=new Float64Array(N);h[0]=1;
for(let i=0;i<n;i++){
  if(a[i]>>i&1) throw Error("loop");
  for(let j=i+1;j<n;j++)if(((a[i]>>j^a[j]>>i)&1)!=1)throw Error("not a tournament");
  dp[(1<<i)*n+i]=1;
}
for(let S=1;S<N;S++){
  for(let b=S;b;b&=b-1){
    const i=31-Math.clz32(b&-b),v=dp[S*n+i];
    h[S]+=v;
    for(let w=a[i]&~S;w;w&=w-1){
      const x=w&-w;
      dp[(S|x)*n+31-Math.clz32(x)]+=v;
    }
  }
  if(!Number.isSafeInteger(h[S]))throw Error("overflow");
}
let P=0n;
for(let S=0;S<N;S++)P+=BigInt(h[S])*BigInt(h[F^S]);
const H=BigInt(h[F]),g=(a,b)=>b?g(b,a%b):a;
if(H!==81023633635n || P!==2757393396376n || g(H,P)!==1n ||
   !((H&1n)&&!(P&1n)&&(H%3n)&&(P%3n)) || P**1000n<=2n**41310n)
  throw Error("separator");

```

Terminal subset counts are below \(18!<2^{53}\), so even the double DP rows add exact integers.

## 2. Certifying more than 0.4 bits per vertex

Append \(j\) copies of this tournament by ordered join and then the strong singleton. Its scalar is \(H^jD+P^jU\), and it decodes the pair when \(D<P^j\): invert \(H^j\) modulo \(P^j\), then subtract \(H^jD\) and divide. The inherited dyadic compiler sets \(D\) to \(H^{-j}\) times the target, with \(U\) cleared in the required dyadic precision. At odd primes choose a primitive terminal pair reading the target in the new row: at least one coefficient is a unit at every prime, and both are units at 3 so an off-axis solution exists, just as for the sink closure. This uses the [same exact-order mixing bank](slack_seminar_chan_pak_mixed_moduli_exact_vertex_orders_20261210.md), with bounded spare vertices taken as common prefix sinks before mixing. Fix \(j\) from a uniform upper bound on \(D\) before choosing its dyadic target. Bucket by compiler vertex cost and the optional rail move as in the established argument; the upper bound for \(D\) was chosen uniformly over those buckets. Mixed pairs still decode their free words by stripping the positive matrices before the diagonal closure.

Each free letter \(s\) now has the sufficient effective cost
\[
 w_s=s+2+\frac{200}{459}\big(s+1+\log_2(1+2^{-s})\big),
\]
because \(18/\log_2 P<200/459\), certified by the power inequality in the replay. This is the earlier independent-letter calculation, without any projective pressure improvement. Here are exact lower numerators for \(10^9\,2^{-(2/5)w_s}\) for \(s=1,\dots,22\):

```
318521324, 220831013, 151062311, 102471613, 69180574, 46586568, 31330413, 21056247, 14146508, 9502633, 6382661, 4286877, 2879195, 1933733, 1298732, 872251, 585818, 393444, 264243, 177469, 119191, 80050
```

Their sum is 1,003,962,868. For each numerator \(u_s\) the check is
\[
 u_s^{2295}\,2^{918(s+2)+400}(2^s+1)^{400}\le(10^9)^{2295}.
\]
It follows that the finite-alphabet pressure root is strictly above \(2/5\). Choosing one optimized multiset as in the cited proof gives the \(0.4N-O(T+\log N)\) diversity lower bound on the logarithm at order \(N\) and in each prescribed odd residue class, with the existing setup cost \(T=O((a+1)^2+(a+1)\log(2m))\) for modulus \(2^a m\), whenever enough vertices remain after setup. The independent-letter numerical root for the actual separator is about 0.40089, but the strict certificate here uses only integers and the 22-letter subset.

## 3. What the two-path count measures

There is a complementary structural identity. Merge two disjoint directed lists by placing the winner of the two current heads, using the remaining list if one is empty. The resulting list is a Hamilton path: the vertex just placed beats both next candidates, since it beats the other head and its own successor. Recording the color (source list) of every item makes this merge injective on ordered two-path covers.

For a fixed Hamilton path \(v_1,\ldots,v_n\), put \(b_j=\max\{i<j:v_j\to v_i\}\) or \(-1\) if the set is empty. The exact number of color words in its merge fiber is \(2\sum_j f_j\), with
\[
 f_1=1,\qquad
 f_j=\sum_{t=\max(1,b_j+2)}^{j-1} f_t\quad(j>1).
\]
Indeed, for a coloring to be in the fiber, \(v_i\) must beat the next occurrence of each color, when present. A backward chord \(v_j\to v_i\) prevents a color change at \(j\) precisely when the previous color run covers \(i+1,\ldots,j-1\). Thus the previous run's start must be at least \(b_j+2\); only the last backward predecessor matters. The recurrence counts run starts, and the first color gives the factor two. Summing the fiber sizes recovers \(P\). In particular \(P\le 2^nH\), with equality exactly for transitive tournaments: a backward chord on any Hamilton path forbids at least one color word. This explains why a large *real* ratio \(P/H\) is not the useful metric for designing the closure; the coprime part of \(P\) is what accounts for the residue-recovery gain.
