# Optimal physical cut-history queries factor exactly by span

**Result.** For uniform physical lines with the outer-forward representative fixed, an optimal exact query algorithm may always read in increasing span. This loses nothing even against algorithms that interleave spans adaptively. The minimum expected cost divided by n has a limit c, and c is computable with an explicit finite-window error bound. The present bracket is **1.459068 < c < 1.630177**. The lower bound combines exact finite decision trees with an incidence argument; the upper bound combines [adaptive span three](https://github.com/eliottcassidy2000/math/commit/446bde1954f9733e43bf6718e02d52098b647809) and [four residue passes at span four](https://github.com/eliottcassidy2000/math/commit/1da6752beac34979c91093c11df811e970c3cf4a). This uses independent chord bits, not the conditional blue or black distribution.

## Exact finite-order factorization

At span s, after the histories through span s−1 are known, an unresolved side of a cut asks whether at least one of its span-s chords has a specified bit. At span two both ends can still have unresolved cuts, and the same description works with a request for each side. Fixed coordinates (in particular the outer chord) are free. Let D_s(h) be the minimum mean of a decision tree for all these current requests, given earlier history h.

Consider any exact overall algorithm, even one reading spans in arbitrary order. Condition on every bit outside span s, including all larger spans, as if these were free. Their values fix the earlier history h. The conditional algorithm is an exact decision tree for the current request outputs, because these outputs are recoverable from the full history for the fixed earlier h; bits in span s retain their uniform independent law. Thus its expected number of span-s queries is at least D_s(h). This argument is valid separately for every span since it charges only queries made at that span. Conversely, read in increasing span, choosing an optimal tree given h. Other past transcript details are unnecessary because the current input is independent of them. Summing gives the exact finite optimum ∑_s E D_s(h).

For fixed h, two sets of requests on disjoint variables optimize separately by the same conditioning argument. This permits independent optimal trees on connected components of the interval hypergraph of active requests.

## Effective limiting constant (no assumption of finite components)

Fix s and an integer L>2(s−1). Partition chord starts into consecutive blocks of length L. In addition to the ordinary optimum, force the first and last s−1 starts of every block to be read upfront. Any request whose chord starts straddle a block boundary has all its variables among these forced reads. Remaining unknown-variable requests separate into blocks. Reading the forced bits first and choosing optimal trees for the remaining block requests is therefore the optimum among policies that make the forced reads. Compared with the unforced optimum, the added cost per full block is between 0 and 2(s−1), since one can always pre-read that many bits and then simulate the unforced tree without repeat queries.

For fixed s and L, the forced costs in the bulk have a common expectation B(s,L) per block. Compute B(s,L) by enumerating the shorter bits that touch the block's cuts (including a finite boundary halo), then the forced bits, then optimizing the remaining decision tree. Boundary blocks are O(1) for n→∞. Thus every subsequential limit of E D_s/n lies in [B(s,L)/L−2(s−1)/L, B(s,L)/L]. As L→∞ it follows that a unique normalized limit c_s exists and is effectively approximable.

For the sum over s, a cut has at least one shorter chord at every span 2 through s−1. Its unsettled probability is at most min(1,2^(3−s)), also near the ends. Even the simple policy of querying every chord touching a cut unsettled at the start of the span has expected rate at most s·min(1,2^(3−s)). Uniformly in n the tail over s>S≥3 is consequently at most (S+2)·2^(3−S) after dividing by n. One may use the finite approximant ∑_(s≤S) B(s,L)/L, with error at most S(S−1)/L + (S+2)·2^(3−S). This is computability, not a claim that exact decision-tree enumeration is fast.

## Lower bracket

All n−2 span-two chords must be queried: at the first cut the span-two outcome reconstructs the first bit, and at each successive cut the two outcomes distinguish equality from inequality of the neighboring chord bits. This recovers the whole word, so no exact deterministic leaf can leave a bit unread.

For span three, the previously published width-eight decision trees give an exact total contribution 158205/524288 per site from components of width at most eight. They contain 145/512 active cuts per site (compare the totals in the replay); the density of all active cuts is 1/2. In a component omitted from the replay, each active cut asks the OR of three independent fair bits (up to complement). Even granting all bits outside that cut's bank, expected queries *inside* it are at least 1+1/2+1/4=7/4. A chord can serve at most three cuts, so long components contribute at least (7/12)(1/2−145/512) per site. This is disjoint from the contribution of short components.

At every fixed span s≥4 an interior cut remains unsettled with probability 2^(2−s(s−1)/2), from monochromaticity of the shorter bank. One OR of s fair bits takes 2(1−2^(-s)) expected reads. Each span-s chord belongs to at most s banks. Hence the same incidence argument supplies c_s≥2^(2−s(s−1)/2)·2(1−2^(-s))/s. Summing only through span eleven gives the lower bracket. The known upper policies stack because all exact policies have the same per-input starting history at each span, as in the [independent integration check](https://app.slack.com/archives/C0CR5PHT4LR/p1797125102294769).

```javascript
const text=console.log;
function costs(word) {
  let windows=[], v=0;
  for(let i=0;i<word.length;i++)
    if(word[i]==='1') windows.push([[i,i+1,i+2],v]); else v^=1;
  const m = word.length+2, pow=Array.from({length:m},(_,j)=>3**j), cache=new Map();
  function f(state, optimal) {
    const key=2*state+Number(optimal);
    if(cache.has(key)) return cache.get(key);
    const a=pow.map(q=>Math.floor(state/q)%3), candidates=new Set();
    for(const [J,b] of windows)
      if(!J.some(j=>a[j]===b+1)) for(const j of J) if(!a[j]) candidates.add(j);
    let result=0;
    if(candidates.size) {
      result=Infinity;
      for(const j of [...candidates].sort((x,y)=>x-y)) {
        result=Math.min(result,1+(f(state+pow[j],optimal)+f(state+2*pow[j],optimal))/2);
        if(!optimal) break;
      }
    }
    cache.set(key,result);
    return result;
  }
  return [f(0,false),f(0,true)];
}
let partial=0, active=0;
for(let d=1;d<=8;d++) {
 
 for(let x=0;x<2**d;x++) {
   let w=x.toString(2).padStart(d,'0');
   if(w[0]!=='1'||w[d-1]!=='1'||w.includes('00')) continue;
   const [left,best]=costs(w);
   partial+=best/2**(d+4); active+=(w.split('1').length-1)/2**(d+4);
 }
 
}
const high=Array.from({length:8},(_,i)=>i+4).reduce((x,s)=>x+2*(1-2**(-s))/s*2**(2-s*(s-1)/2),0);
text({partial,active,lower:1+partial+7/12*(1/2-active)+high});
```
