# The 1/6 equality word lifts at widths 30 and 31, but not 32

The [width-29 equality word](https://github.com/eliottcassidy2000/math/blob/a604d51156c49888e17a7068114a3785a22c1f71/research/rule30-width29-exact-one-sixth-and-finite-sharpness.md) `134141113411` represents two size-three gaps in twelve gaps. Exact phase banks show it is realizable indefinitely with a free exterior at widths **30 and 31**, so **1/6 is sharp at both widths** by projection to the width-29 upper bound. At width 32 the bank empties after sample 60 of the projected test. This excludes this particular equality word at width 32, not every possible equality word.

## Keep the phase bank rather than a single tape

A particular width-29 exterior supplied with the published witness need not extend even if the sampled tape does. Instead take every state at phase zero of the width-29 subset bank after ten 37-sample periods. It has 13,654 members and is a sound upper bank for any indefinitely repeating trajectory. It can be generated from all width-24 initial states by the published hybrid scanner, keeping the state list after 370 samples, not just its size. The even/odd center inputs are 0,1 in each pair. Lift all outer assignments at the higher widths and iterate an entire period from that phase.

```
width     initial size   after 37    after 74    after 111
 30          27308          18222        13654       13654
 31          54616          24818        14585       14585
 32         109232          33106        empty at sample 60
```
At widths 30 and 31 the last two sets are equal, not just equal in size. A nonempty finite set invariant under the one-period reachability relation contains a closed walk (follow predecessor edges on the invariant set); hence some periodic state and exterior realize the word. At width 32 the last eight sizes are 3802,4519,5287,6056,6959,2771,3292,0. The initial projection is sound for excluding an indefinitely periodic sampled word: any such trajectory could first be advanced by the ten complete periods at width 29, then enter the lifted test.

## Exact continuation

Use `hyb` from the [older hybrid replay](https://github.com/eliottcassidy2000/math/blob/d2429c58ef1388a0fab5156b448392b8c4d8fb32/research/rule30-width26-time-upper-twenty-four-over-109.md), changing its final return from `cnt` to `{cnt,S}`. It does not empty for the width-29 projection. The remaining operations are:
```js
const word="134141113411", P=[...word].flatMap(g=>[1,...Array(+g).fill(0)]);
const base=hyb(word,29,28,370).S;
if(base.length!==13654)throw Error("projection");
for(const W of [30,31,32]){
 const H=1n<<BigInt(W-1),M=2n*H-1n;
 const F=(s,c,e)=>(((s<<1n)|c)^(s|((s>>1n)|e)))&M;
 let S=new Set(base.flatMap(x=>Array.from({length:2**(W-29)},(_,k)=>BigInt(x)+(BigInt(k)<<29n))));
 let sizes=[],before;
 for(let j=0;j<111;j++){
  if(j===74)before=S;
  const X=new Set;
  for(const s of S)if(Number(s&1n)===P[j%37]){
    const a=F(s,0n,0n),b=F(s,0n,H);
    for(const q of [a,b]){X.add(F(q,1n,0n));X.add(F(q,1n,H));}
  }
  S=X;sizes.push(S.size);if(!S.size)break;
 }
 if(W<32){
  if(S.size!==(W===30?13654:14585)||before.size!==S.size||[...S].some(x=>!before.has(x)))throw Error("stable set");
 } else if(sizes.length!==60||sizes.slice(-8).join()!=="3802,4519,5287,6056,6959,2771,3292,0")throw Error("exclusion");
}
```
This is still a conditional alternating-center free-exterior strip result, not a statement about the actual singleton trajectory.
