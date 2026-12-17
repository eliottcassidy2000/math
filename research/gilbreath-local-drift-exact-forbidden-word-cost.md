# Exact stationary drift cost of forbidding any one binary word

The [constant-run result](https://github.com/eliottcassidy2000/abstract-structures/blob/51a159b125db5b6b3313d3a50cb64be09bd743d2/research/gilbreath-local-word-drift-sharp-constant-run-barrier.md) extends to every named binary word. There are exactly two exceptional *shapes*: a constant prefix of length b−1 followed by the opposite bit. For those words, the cheapest policy acts one step earlier and suppresses the whole constant prefix. For every other word, **use fair bits until the next bit would be able to complete the word, then force its opposite**.

Here cost is stationary mean absolute signed conditional bias, E|2 Pr(next bit=0 | past)−1|. This is a drift-only theorem about stationary bit processes, not a statement about Granville's process or prime gaps.

## Explicit optimum

Let w have length b. For a finite string s define

    G(s) = Σ 2^i over 1≤i≤b such that w[0:i] is a suffix of s.

Let v=w[0:b−1], and let bar(w_last) be the opposite of the final bit. Except for the two special words when b≥2, the minimum cost of forbidding w is

    2 / (G(w) − G(v bar(w_last))).

For w=a^(b−1)·(1−a) with b≥2 it is instead 1/(2^(b−1)−1). For b=2 an exceptional word can tie the bound at its final state, but the earlier intervention still attains it. The constant words recover 1/(2^b−1).

## Prefix potential and the sharp state

In the observed past take k to be the longest proper prefix length of w appearing as a suffix. Set F to the sum of 2^i for all proper prefix suffixes. Each old suffix extends with probability 1/2 under a fair next bit; the new length-one candidate contributes one in expectation. Thus if Y indicates a completion of w, the conditional increment F(new)−F(old)+2^bY has expectation

    1 + β [G(w[0:k]·0) − G(w[0:k]·1)]/2,

where β is the signed conditional bias in favor of zero. In stationarity with no completions, the cost is therefore at least 1/max_k D_k, where D_k is the absolute value of the bracket coefficient. No Markov assumption is needed for the bound.

Here is why the final state maximizes D_k except for the stated shapes. Write B=G(v bar(w_last)). If v is not constant, the opposite final step cannot leave a suffix of length b−1, since this would make v invariant under a one-step shift. Thus B≤2^(b−1)−2, and D_(b−1)≥(2^b−B)/2 >2^(b−2). For k≤b−3 both continuations have length at most b−2, so D_k≤2^(b−2)−1. At k=b−2 either continuation not giving v also has prefix-suffix sum ≤2^(b−1)−2, hence cannot exceed 2^b−B. It remains to compare G(v) with 2^b−B:

- If the opposite final step has no prefix suffix of length b−2, then B≤2^(b−2)−2. The nonconstant v cannot have a border of length b−2, so G(v)≤2^(b−1)+2^(b−2)−2. Their sum is below 2^b.
- Otherwise the length-(b−2) overlap with the opposite step makes v two-periodic. Since v is nonconstant, it alternates. The powers appearing in G(v) have lengths of the parity of b−1, while those in B have lengths of the parity of b−2. The two lists are disjoint and their sum is at most 2^b−2.

If v is constant and w is constant, D_(b−1)=2^b−1. If v is constant but the final bit changes, D_(b−1)=1 and the maximum 2^(b−1)−1 occurs at k=b−2. These assertions follow by summing the geometric series of matching constant suffixes.

For a nonexceptional word, run the finite prefix automaton with fair transitions except at the final pre-completion state, where the alternate bit is forced. A stationary law exists on this finite chain, and the prefix state is determined by the observed past (after b−1 bits even from an arbitrary start). All nonzero bias is concentrated at a maximizing state and points against completion, so the telescoping bound is equality. For exceptional words forbid the constant prefix by the same constant-word construction at length b−1; its exact cost attains the lower bound for the longer word. This identifies the exact obstruction for arbitrary named words while leaving the [sieved random local-word comparison](https://github.com/eliottcassidy2000/math/blob/a5b259c95689558986e44ee969568977ab2ea0d8/research/gilbreath-granville-local-named-words-adversarial-budget.md) and its actual-prime counterpart separate.

## Replay

The finite check verifies the potential and maximizing-state classification for all 8,190 words of lengths 1 through 12.

```js
let checks=0;
for(let b=1;b<=12;b++)for(let m=0;m<2**b;m++){
 const w=m.toString(2).padStart(b,"0");
 const F=(s,max)=>{let z=0;for(let i=1;i<=max;i++)if(s.endsWith(w.slice(0,i)))z+=2**i;return z;};
 const D=Array.from({length:b},(_,k)=>{
    const s=w.slice(0,k),g=F(s, b-1),a=F(s+"0",b),c=F(s+"1",b);
    if((a+c)/2-g!==1)throw Error("potential");
    return Math.abs(a-c)/2;
 });
 const exceptional=b>=2&&w.slice(0,b-1)===w[0].repeat(b-1)&&w.at(-1)!==w[0];
 const target=exceptional?2**(b-1)-1:D[b-1];
 if(Math.max(...D)!==target)throw Error([w,D]);
 checks++;
}
if(checks!==8190)throw Error(checks);
```
