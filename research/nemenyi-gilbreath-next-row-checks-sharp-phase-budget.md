# One higher-row probe cuts the adaptive Gilbreath phase budget to six

The [eight actual prime blocks](https://github.com/eliottcassidy2000/math/blob/a230ef00369b404ff8255c2a0e17fb260244788d/research/weil-gilbreath-near-dyadic-prime-shore-fibres-and-fault-budget.md) have identical coarse shores and run through the full even-parity four-phase fibre at depth 13. Only depth-13 reads need [seven probes, even with feedback](https://github.com/eliottcassidy2000/math/blob/6bb61cbf7e1570a34d70ab040cfdc91c3efbe293/research/hardy-gilbreath-adaptive-phase-read-lower-bound.md). Allowing distinct named cells at depth 14 changes the optimum to **six**. One higher-row probe suffices with feedback, and exactly two are necessary and sufficient in a fixed six-probe bank. One adversarial error is charged per reported cell across both rows, not per underlying source site.

## Adaptive six

Number depth-13 positions from 0. Read the first four phase coordinates b0,b1,b2,b3. If reported parity is even, no error occurred and the word is known. Otherwise the one error has already occurred. Read the actual depth-14 cell 0: its parity is b0 XOR b1 because absolute difference agrees with subtraction modulo 2. Comparing with the reported pair localizes the error to {0,1} or {2,3}. Now read the fresh depth-13 position 4 or 6 respectively, whose parity equals b0 or b2. This identifies the error within the pair without rereading any cell. The depth-14 report must be an independent observation: XOR of the original possibly corrupted reports does not supply this test.

## Fixed six and sharp bounds

Identify the even word by (b0,b1,b2). First read the four phase bits as before, and also read positions 0 and 1 in depth 14. The six masks are 1,2,4,7,3,6 in little-endian notation. They are all nonzero masks except 5. Every nonzero phase difference pairs to 1 on four of the seven nonzero masks, hence these six transcripts have distance at least three (exactly three for some differences).

Any fixed six-probe bank of linear parity reports correcting a single error must have six distinct nonzero masks: write d(w) for the transcript weight of phase difference w, so d(w)≥3 for w≠0. If a nonzero mask m occurs c times, the sum of d(w) over the three nonzero w orthogonal to m is at most 2(6−c), since each other mask is 1 on either zero or two of those differences. Thus 9≤2(6−c), giving c≤1 for all m. A zero mask could be removed to give a five-query bank, impossible by the next bound. Only four distinct masks are available at depth 13, so at least two higher-row reports are needed in a fixed bank. For adaptive six, using zero higher-row reports would contradict the original seven-read lower bound.

In any binary adaptive tree of worst depth q, pad branches to length q for counting. Each legal word can lead to q+1 different transcripts, obtained by giving no wrong answer or one wrong answer at each position: two distinct error positions give opposite answers at the earlier one, where both traverse the same node. Sets of transcripts are disjoint across words in a correct decoder. For eight words, 8(q+1)≤2^q fails at q=5, even for arbitrary binary queries.


## One error plus one announced erasure: exactly seven mixed-depth probes

The preceding protocols depend only on the phase word, so they also apply to the [full 64-tape actual consecutive-prime fibre](https://github.com/eliottcassidy2000/math/blob/a267f7ac60d5a65e07b4861bf785d9eacbeb3841/research/euclid-gilbreath-full-raw-prime-seam-hybrid-faults.md), which realizes all eight phase words with multiplicity. To handle one wrong report and one announced erasure together, add depth-15 position 0 to the fixed bank of six. Since (1+E)^2=1+E², its parity is b0 XOR b2, exactly the missing mask 5. The resulting seven named cells realize all seven nonzero linear forms, the binary [7,3,4] simplex code. Distinct words still have distance at least three after one coordinate is erased, so they are uniquely decodable with one further wrong bit. Seven is also adaptively optimal, even with unrestricted binary probes: an erasure declared on the first attempted query leaves all eight words and one wrong answer still possible, requiring six further queries by the counting bound. This decodes the phase word, not the six raw seam bits themselves.

## Dyadic generalization

For the full affine even-parity h-phase fibre with h=2^k, read the h named phase cells after subtracting the known affine offset. If parity is wrong, the error is spent. Bisect the remaining contiguous phase block, each time using the parity of its left half as one fresh read. A length 2^j XOR is exactly one cell at depth d+2^j−1, at the starting position of that half: its Pascal coefficients are all 1 modulo 2. (For a known affine offset, subtract the corresponding XOR offset.) At the final size-two block, the required singleton can instead be read in the next phase period, provided at least one phase of that pair has a duplicate named position. A lane of length 2h−1 suffices. These bisections give h+k reads with k−1 higher-row probes. For q=h+k−1 the counting bound 2^(h−1)(q+1)≤2^q fails, since h+k>2^k. Thus h+log2(h) is sharp in this model, with actual-prime equality established here only for the supplied h=4 fibre.

This repairs phase parity, not depth-13 integer magnitudes or the infinite leading wall. The distinction is the same one in the [exact versus noisy trace atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/exact-vs-noisy-traces/README.md): the extra check has to exist as a separate observation at the error layer, not just as a formal identity.

## Exact replay of the four-phase decoder

```js
const par=x=>((x>>2)^(x>>1)^x)&1;
const bank=[1,2,4,7,3,6];
const words=Array.from({length:8},(_,w)=>bank.reduce((m,c,j)=>m+(par(w&c)<<j),0));
function read(w,lie){
 const phase=[1,2,4,7];let count=0;
 const probe=c=>par(w&c)^+(++count===lie);
 const values=phase.map(probe);
 if(values.reduce((a,b)=>a^b,0)) {
  const left=(probe(3) !== (values[0]^values[1]));
  const j=left?0:2;
  const wrong=probe(phase[j])!==values[j]?j:j+1;
  values[wrong]^=1;
 }
 return [values[0]+2*values[1]+4*values[2],count];
}
const dist=(a,b)=>((a^b).toString(2).match(/1/g)??[]).length;
let max=0,min=6;
for(let w=0;w<8;w++){
 for(let lie=0;lie<=6;lie++){
  const [got,n]=read(w,lie);
  if(got!==w)throw Error('adaptive decoder');
  max=Math.max(max,n);
 }
 for(let v=0;v<w;v++)min=Math.min(min,dist(words[v],words[w]));
}
if(max!==6||min!==3)throw Error('budget');
console.log({max,min,words});
```
