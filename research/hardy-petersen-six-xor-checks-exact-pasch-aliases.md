# Six XOR checks force one or three Petersen aliases

The [two-fault observer proof](https://github.com/eliottcassidy2000/abstract-structures/blob/f591222a41bcf8cc60cc7549b02feba2f51762d0/concepts/exact-vs-noisy-traces/projective-plane-petersen-flag-xor-vs-nonlinear-repair.md) reduces six proposed XOR checks to six column words in the binary six-cube. Every weight-two physical difference occurs, so the words must have mutual distance at least three. Every weight-four physical difference occurs, so each four-column zero sum is fatal. The earlier replay excludes six checks. Here is a search-free proof and the full count of distinct bad difference masks.

**Theorem.** For any six binary length-six words at mutual distance at least three, append one overall parity coordinate. If the six extended words are all at distance four, there are exactly three zero-sum four-subsets. Otherwise there is exactly one distance-six pair and exactly one zero-sum four-subset. Parity extension is injective and linear, so this also counts the original aliases.

In the seven-cube the sum of pair distances is at most 7·9=63, since a coordinate with k ones contributes k(6−k). With 15 pairs at distance four or six, at most one pair reaches six.

*No long pair.* Translate one word to zero. Every other word has weight four and meets every other nonzero word in two coordinates. Their span is binary self-orthogonal in length seven, so its dimension is at most three. Six distinct points force dimension three. In this affine three-cube the six words omit two points. Zero-sum four-subsets are affine planes: of the 14 planes, each omitted point lies on seven and the pair lies on three. Exactly three planes avoid both omitted points.

*One long pair.* Translate and permute so the pair is 0000000 and 1111110. Each other word has weight four and must have a 1 in the final coordinate: at distance four from 1111110 it meets that support in three positions. Its missing positions in the first six coordinates form a triple. The four triples meet pairwise at exactly one point. No point can occur in three of them, since this would require six distinct other points on a five-point remainder. There are twelve incidences on six points, hence every point occurs twice, so the four middle words XOR to zero. In fact the six coordinates identify with the six pairs of the four triples, and the triples are the four stars of K4: this is exactly one side of a [Pasch trade](https://github.com/eliottcassidy2000/math/blob/009f42ee057f73b4910a319b3d7967f6cad62a00/research/hypergraph-pasch-trade-pairwise-gram-frobenius-marked-cokernel.md). A four-subset with one extreme and three middle words cannot sum to zero: the last coordinate is 1. A four-subset with both extremes and two middle words would give a second distance-six pair. Thus the single obstruction is precisely the middle four.

Both cases occur. Translating to contain zero leaves 630 unordered examples of each type in length six. A one-alias example is found by the replay. This identifies a literal incidence bridge to the separate [projective-plane tournament triangle read bank](https://github.com/eliottcassidy2000/math/blob/2d2c0328aea3296219d570e61c5908fab106ff1d/research/projective-plane-tournament-triangle-one-error-bank.md), where Pasch sides appear as omissions. The repair observer is not a tournament reconstruction and does not alter the difference between fair and unrestricted checks, nor prove joint realization of the original pair laws.

```js
const pop=x=>x.toString(2).replaceAll("0","").length;
const pool=Array.from({length:64},(_,i)=>i).filter(i=>pop(i)>=3);
const count=[0,0]; let witness;
function visit(A,k) {
  if(A.length===6) {
    let long=0, alias=0;
    A.forEach((x,i)=>A.slice(i+1).forEach(y=>long+=+(pop(x^y)>=5)));
    for(let m=0;m<64;m++) if(pop(m)===4)
      alias+=+(A.reduce((a,x,i)=>a^((m>>i&1)?x:0),0)===0);
    if(long>1 || alias!==(long?1:3))throw Error("classification");
    ++count[long]; if(long&&!witness)witness=A; return;
  }
  for(let i=k;i<pool.length;i++)
    if(A.every(x=>pop(x^pool[i])>=3))visit([...A,pool[i]],i+1);
}
visit([0],0);
if(String(count)!=="630,630")throw Error("counts");
console.log(count,witness);
```
