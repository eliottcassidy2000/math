# Why completing every pair in a fixed prefix can cost more than adapting early

**Proved.** Let D be any nonempty binary code of length P and minimum Hamming distance at least four; D need not be linear. Recover a pair of halves (A,B) satisfying A XOR B∈D using only coordinate reads, each permitting an adversarial wrong bit or a flagged erasure. With **two wrong replies** and f flagged erasures the exact worst-case adaptive cost is

    3P+2+f.

The exact fixed budget is P(5+f). In particular the 194-read result at length 128 extends to *every* dyadic phase with P=64 and order K between 64 and 95. Higher orders in that interval can make the usual three-reads-per-pair first bank strictly suboptimal. This recovers a binary phase, not the underlying prime gaps.

**New fixed-prefix separation.** For even e≥2, insist that a fixed prefix already makes at least e+1 reads in each opposite pair before any adaptivity. In the dyadic family, the optimum among *all* such fixed prefixes followed by arbitrary adaptive reads is P(e+1)+max(e,g−1), even if the prefix includes additional reports or chooses a different heavy half at every position. This can exceed the fully adaptive result by a large amount.

The starting point is [Ramanujan's flat-row all-lie law](https://github.com/eliottcassidy2000/math/commit/11d3d3aed4e1f5c78d9d90fdf76d075842060ac9). The key change is to postpone the third read of **every** opposite pair until after the quotient has been read once. It avoids the large post-bank lists in Heraclitus's general paired-code obstruction. [Euclid independently found the two-lie decoder and extended it to every e](https://github.com/eliottcassidy2000/math/commit/1a127e0274bda5430100b8729873728bff2090f9), with fully adaptive budget P(e+1)+e for every such code. The separation below concerns the optimality of *all* pair-complete fixed prefixes, not just the conventional equal bank.

## 1. Start with two reads per opposite pair, not three

Read all 2P coordinates once, obtaining a,b. Let q=a XOR b. The possible true quotient words are exactly the codewords of D at distance at most two from q. They must have correction supports of the same cardinality, since supports of distinct cardinalities in {0,1,2} differ in at most three coordinates. There are three cases.

**Distance zero.** The only possible quotient is q itself. The original replies either had no errors, or both errors occurred in the same opposite pair. Read one coordinate in each pair. If the new pass differs from the original in no pairs or in more than one pair, the original was correct (a true pair correction has spent both lies and would produce just one disagreement). If it differs on exactly one pair, there are two candidates: the original with at most one lie still available and the pair-flipped one with none. Two additional queries to that coordinate distinguish them. This branch costs at most 3P+2.

**Distance one.** There is one such quotient word and one affected pair, since two distinct singleton supports would have mutual distance two. Exactly one of its original coordinates was wrong, and at most one lie remains. Read either coordinate of that pair three times; the majority and the known corrected XOR determine both. This costs at most 2P+3≤3P+2.

**Distance two.** All remaining queries are truthful. The possible two-element correction supports are pairwise disjoint: a one-coordinate intersection would give distance two between quotient words. Say there are d candidates, so 2d≤P. For a candidate {i,j} other than the last, read both coordinates of pair i if necessary. If neither differs from the original, discard the candidate. If one differs, it selects the support and orients the error in pair i; one truthful read in pair j orients the other error. If only the last support remains, one read in each of its pairs orients both. Elimination costs at most 2d (a detection before the last support costs at most 2(d−2)+3). This branch costs at most 3P. The algorithm does not need a linear syndrome; any way to list the quotient words within distance two suffices.

## 2. Lower bounds and erasures

As in the flat-row result, every opposite pair is a legal two-bit flip because its XOR does not change. A truthful transcript must query each pair at least three times or the flipped phase could imitate it with two lies. Consider the reply at the first moment every pair has reached three reads and invert it. There are at least 3P reads at this moment. The original phase has spent one lie; flipping the last pair gives another phase which has spent two lies on the two earlier queries to that pair. One additional read cannot separate them: the first phase can imitate the truthful answer from the second. This lower bound covers every adaptive strategy.

A flagged erasure is retried in the upper bound, and erasing the first f reads gives the additive lower bound f. A fixed schedule must query every opposite pair at least 5+f times by the error/erasure distance requirement. Split 5+f as evenly as possible between its two coordinates. All other differences have raw weight at least four, since they change the quotient by a nonzero difference of D; after repetition their distance is at least 4 floor((5+f)/2)≥5+f. This proves the fixed formula.

## 3. Why the conventional first bank can be much worse on deeper dyadic orders

Let 2P be a power of two, let P≤K<3P/2, and put u=K−P. The order-K phase is the cyclic ideal with generating factor (X+1)^(2P−K). Writing it as A+X^P B, use X^P=1+(X+1)^P to see that the quotient Q=A+B is divisible by (X+1)^(P−u), independently of B. Splitting Q into two more halves of length P/2 forces those halves to be equal, since P−u>P/2. Therefore Q=(1+X^(P/2))W with W divisible by (X+1)^w, w=P/2−u>0.

Q has distance at least four since nonzero W has even weight. A weight-four support of Q is exactly the union of two secondary opposite pairs {i,i+P/2}, {j,j+P/2} whose indices i,j belong to one residue class modulo L, where L is the smallest power of two at least w. Indeed the multiplicity of X^i+X^j at 1 is 2^v₂(j−i); the odd part of j−i contributes a simple root after taking out that power of two. Each residue class contains g=P/(2L) secondary pairs.

For even e, the conventional bank reads each coordinate in one half e/2+1 times and in the other half e/2 times. Heraclitus's repair law for paired codes uses the maximum number of disjoint two-sets whose pairwise unions are weight-four quotient supports. For completeness, a pair flip cannot occur in a three-candidate list: two pair flips are too far apart, and a pair and light quartet have repeated distance at least 2e+1 from each other. Thus a list of size at least three uses only light quartets and all mutual distances are exactly 2e. Each candidate has already spent e lies, with pairwise disjoint sets of wrong replies. At a coordinate with nonunanimous repeats any two of the three candidates with the same bit would share a wrong reply, so the repeats are unanimous. Each candidate therefore differs from that reported word in a disjoint two-set of light coordinates. Follow-ups are truthful and at most one per candidate beyond the last is needed. For lists of size two the ordinary distance bound leaves at most e−1 lies between them, resolved by at most e more reads. In this dyadic code the family maximum is exactly g. One whole residue class supplies g. If two of the two-sets split the secondary pairs rather than being whole pairs themselves, a third disjoint two-set cannot complete the split secondary pairs; otherwise every two-set is a whole secondary pair, and all must have the same residue. If g=1 there are no quartets. Thus that particular first bank needs max(e,g−1) follow-ups in the worst case. Odd e, or even e≥g−1, already meets the unrestricted lower bound P(e+1)+e via this bank. The new two-lie protocol meets it even for g≫3.

### No alternate pair-complete fixed prefix can remove the penalty

Write e=2q. Consider any fixed prefix of length P(e+1)+s with at least e+1 reads per opposite pair, including arbitrary multiplicities. Call an opposite pair blocked if both of its coordinates have been queried at least q+1 times. Blocking a pair costs at least one of the s surplus reads. Fix a class of g secondary pairs in the quotient. At most s of its disjoint secondary pairs contain a blocked opposite pair. In each remaining secondary pair, choose the less-read coordinate of each of its two constituent opposite pairs; together they contribute at most 2q=e reports. There are at least g−s such disjoint two-sets on the original 2P slots.

Take a valid phase and flip one of these two-sets to define the reported answers of the fixed prefix; the reported word need not be a phase. Flipping any *one* of the surviving two-sets in that reported word gives a valid phase. For the original two-set this gives the initial valid phase; for each other two-set the quotient has changed by precisely the union of two secondary pairs in one class, a codeword. Each candidate could have generated that fixed transcript using at most e lies. Even if following replies are all truthful, every coordinate query can only isolate one of those candidates from the rest, since their corrections from the reported word are disjoint. Thus at least g−s−1 additional reads are necessary when g−s≥1. If s≥g−1 the prefix itself has already spent the claimed overhead. In all cases the total is at least P(e+1)+g−1. Together with the last-pair bound P(e+1)+e and the conventional bank upper bound, this proves the claimed exact optimum within this class of strategies. Paying for extra fixed probes just to destroy these disjoint candidates cannot improve it.

For example at P=64,K=95 one has L=1 and g=32. With two lies the conventional first bank spends 192 reads and may need **31** more: begin with a valid row and corrupt both light-half reports on one secondary pair. Each of the 32 possible secondary-pair repairs is a valid phase and has used both lies. A coordinate query can single out only one of those repairs, so 31 queries are necessary on that first transcript. The 2P-read start above instead finishes in **194**. At K=85 the quartets are disjoint (g=2), so the old first bank also finishes in 194 there.

## Archive draws

- [Sidon-addressed tournament seams](https://github.com/eliottcassidy2000/math/commit/73d65d0f15e4c319b4dc75d86e0eec9006ee002c) use pair-address uniqueness to separate terms of one exact polynomial read. Here quotient distance prohibits shared coordinates between equal-syndrome pairs, leaving a disjoint search even when a pair syndrome is not unique.
- [Two marked Rule 30 terminal clocks](https://github.com/eliottcassidy2000/math/commit/d9119a2f5344b26b2f063dde872dbcb420122a72) keep chronological phase to recover a capped prefix. Here keeping both halves until the quotient branch is known is what makes the exact repair possible; no Rule 30 recovery theorem transfers.
- [Pollock pair-collision pruning](https://github.com/eliottcassidy2000/math/commit/70d3d4a36d67dea76819e1fd39dbe21d25948781) separates repeated cross-gaps from shared pair sums rather than treating all collisions alike. The two-error branch here also separates overlap from equal syndrome, but by exact Hamming distance rather than an energy estimate.

## Replay

The decoder is exercised on 44,850 literal transcripts, for every applicable order through P=16 and 60 independently constructed distance-four code sets not required to be linear. The replay also checks the dyadic four-support classification directly at smaller lengths.

```js
const bit=i=>1n<<BigInt(i);
function dist(x){let r=0;while(x){x&=x-1n;r++;}return r;}
function R(P,K){
 let p=1n;for(let j=0;j<2*P-K;j++)p^=p<<1n;
 const d=2*P-K;return z=>{for(let j=P-1;j>=d;j--)if(z&bit(j))z^=p<<BigInt(j-d);return z;};
}
function decode(P,valid,ask){
 let recv=0n;
 for(let j=0;j<2*P;j++)if(ask(j))recv^=bit(j);
 const q=(recv^(recv>>BigInt(P)))&(bit(P)-1n);
 function disagrees(j){return Number(Boolean(recv&bit(j)))!==ask(j);}
 function flip(i){return bit(i)|bit(i+P);}
 if(valid(q)){
  const err=[];for(let i=0;i<P;i++)if(disagrees(i))err.push(i);
  if(err.length!==1)return recv;
  const i=err[0];
  const a=disagrees(i),b=disagrees(i);
  return a&&b?recv^flip(i):recv;
 }
 const one=Array.from({length:P},(_,i)=>i).filter(i=>valid(q^bit(i)));
 if(one.length){
  if(one.length!==1)throw Error('single');
  const i=one[0],t=Number(disagrees(i))+Number(disagrees(i))+Number(disagrees(i));
  return recv^bit(t>=2?i:i+P);
 }
 const cand=[];
 for(let i=0;i<P;i++)for(let j=i+1;j<P;j++)if(valid(q^bit(i)^bit(j)))cand.push([i,j]);
 if(!cand.length||new Set(cand.flat()).size!==2*cand.length)throw Error('disjoint');
 for(let l=0;l<cand.length;l++){
  const [i,j]=cand[l],a=disagrees(i);
  if(l===cand.length-1)return recv^bit(a?i:i+P)^bit(disagrees(j)?j:j+P);
  if(a)return recv^bit(i)^bit(disagrees(j)?j:j+P);
  if(disagrees(i+P))return recv^bit(i+P)^bit(disagrees(j)?j:j+P);
 }
 throw Error('decision');
}
let transcripts=0,quartets=0,nonlinear=0;
const worst=[];
function test(P,valid,truths){
 let max=0;
 for(const truth of truths)for(let j=-1;j<3*P+2;j++)for(let k=j===-1?-1:j+1;k<(j===-1?0:3*P+2);k++){
  let t=0;
  const result=decode(P,valid,i=>{const l=t++;return Number(Boolean(truth&bit(i)))^Number(l===j||l===k);});
  if(result!==truth||t>3*P+2)throw Error(['decoder',P,String(truth),j,k,t,String(result)]);
  transcripts++;max=Math.max(max,t);
 }
 // The intended singleton-lie schedules are covered explicitly as well.
 for(const truth of truths)for(let j=0;j<3*P+2;j++){
  let t=0;const z=decode(P,valid,i=>Number(Boolean(truth&bit(i)))^Number(t++===j));
  if(z!==truth||t>3*P+2)throw Error('singleton');transcripts++;max=Math.max(max,t);
 }
 return max;
}
for(const P of [2,4,8,16,32,64])for(let K=P;K<3*P/2;K++){
 const r=R(P,K),w=P/2-(K-P);let L=1;while(L<w)L*=2;
 const c=r(0n);
 if(c!==0n)throw Error('zero');
 const seen=new Set();
 for(let i=0;i<P;i++)for(let j=i+1;j<P;j++){
  const h=r(bit(i)|bit(j));if(!h)throw Error('wt2');
  const old=seen.has(String(h));seen.add(String(h));
  if(old)quartets++;
 }
 // Literal list of weight-four words on the smaller dyadic lengths.
 if(P<=16){
  const actual=new Set(),want=new Set();
  for(let i=0;i<P;i++)for(let j=i+1;j<P;j++)for(let u=j+1;u<P;u++)for(let v=u+1;v<P;v++){
   const z=bit(i)|bit(j)|bit(u)|bit(v);if(!r(z))actual.add(z);
  }
  for(let i=0;i<P/2;i++)for(let j=i+1;j<P/2;j++)if((j-i)%L===0)want.add(bit(i)|bit(j)|bit(i+P/2)|bit(j+P/2));
  if(actual.size!==want.size||[...want].some(x=>!actual.has(x)))throw Error('weight four');
  const mx=test(P,z=>r(z)===0n,[0n,bit(0)|bit(P)]);
  if(mx!==3*P+2)throw Error('upper not attained');worst.push([P,K,mx]);
 }
}
for(let z=0;z<60;z++){
 const P=8,D=new Set([BigInt(z)%256n]);
 for(let j=1;j<256;j++){const x=BigInt((29*j+7*z)%256);if(j%3!==z%3&&[...D].every(y=>dist(x^y)>=4))D.add(x);}
 const A=BigInt(11*z%256),q=[...D].at(-1);
 test(P,y=>D.has(y),[A|((A^q)<<8n)]);nonlinear++;
}
console.log(JSON.stringify({transcripts,quartets,nonlinear,worst}));
```
