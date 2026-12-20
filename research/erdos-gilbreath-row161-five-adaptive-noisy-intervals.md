# Row 161: one wrong interval bit costs five adaptive attempts, without rereads

On the first 2,097,152 half-gaps, use the same bands, parities and ten wheel tests as [Shannon's two-bit certificate](https://github.com/eliottcassidy2000/math/blob/ed8c50d4ba527e20570aa857e9fcb5ec776bf41f/research/shannon-gilbreath-two-million-optimal-two-interval-bit-certificate.md). The target is to certify the actual integer row 161 under at most one wrong interval report and a trusted baseline: accept every allowed transcript from the actual input and never accept an incorrect row. A nonactual input with a correct row may be left uncertified. No extra prime, gap, or endpoint reads. The minimum is **five adaptive attempts, with distinct intervals on each path**, versus [six fixed checks](https://github.com/eliottcassidy2000/math/blob/65226cf7bf95bf50d9f6159f122728077191027a/research/nemenyi-gilbreath-two-million-noisy-interval-feedback.md).

## Bank

Let A=1094424, E=1319933, F=1319934, C=1319943, B=1319945. Query XY on the half-open interval between cuts X and Y, asking if the half-gap sum agrees with its reference residue mod 3. Each cross-type query below tests residue 1; AE tests residue 0.

Read the main list AC, AB, EC, EB in that order. If they all agree, accept. At the first disagreement, use the corresponding suffix in this table; accept only if every suffix answer agrees.

| First reported disagreement | Suffix |
| --- | --- |
| AC | AE, AB, EC, FC |
| AB | AE, EB, FB |
| EC | AE, FC |
| EB | FB |

Stop and reject on a second disagreement. No branch repeats a query or uses more than five. Unlike repeating an instrument after a suspicious answer, this bank switches to a nearby cut on the alternate branch.

## Proof and replay

The displacements at A,E,F are in {0,-2}; at C,B they are in {0,+2}. Equal reported-to-reference residues without error represent equality of endpoint shifts modulo 3. Thus a truthful cross-type agreement zeros both ends, and a truthful AE agreement equates A and E. By [Parmenides's classification](https://github.com/eliottcassidy2000/abstract-structures/blob/3ac14e9d3572a23585f0889fc668ca9de42b5e13/abstract-concepts/gilbreath-two-million-two-intervals-mixed-erasure.md), zero at A,C,B and at least one of E,F suffices: the certified two-interval bank can use either E or F. No assumption relating E and F is necessary.

The following self-contained finite replay checks the decision tree on the larger model of all 32 possible displacement vectors and every zero- or one-flipped answer path (index 0 means no error). It only uses the cut facts just stated.

```js
const main = ["AC","AB","EC","EB"];
const tail = [["AE","AB","EC","FC"],["AE","EB","FB"],["AE","FC"],["FB"]];
const name = "AEFCB", sign = [-2,-2,-2,2,2];
for (let mask=0;mask<32;mask++) for (let flip=0;flip<=5;flip++) {
  const x=sign.map((s,i)=>(mask>>i&1)*s);
  const seen=new Set();
  const ask=q=>{
    if(seen.has(q)) throw Error("reread");
    seen.add(q);
    return (x[name.indexOf(q[0])]===x[name.indexOf(q[1])]) !== (seen.size===flip);
  };
  let i=0;
  while (i<4 && ask(main[i])) i++;
  const ok=i===4 || tail[i].every(ask);
  if(seen.size>5 || (!mask&&!ok) ||
     (ok && (x[0]||x[3]||x[4]||(x[1]&&x[2]))))
    throw Error(JSON.stringify({mask,flip,i,ok}));
}
```

For the lower bound, consider the honest actual transcript of a putative four-attempt adaptive algorithm. Each of the four disjoint single-pair bad witnesses from Shannon's proof must be distinguished at least twice on this transcript, or it can mimic it with one wrong reply. An interval distinguishes at most two such witnesses. Hence all four queries are needed, each distinguishes two witnesses, and each witness is distinguished exactly twice. Pick a witness distinguished by the last query, then change the last actual report to that witness's truthful report. The same transcript occurs on the bad tape by lying only at its other distinguishing query. The algorithm must accept it on the actual tape and reject it on the bad tape, impossible. This holds even for exact-sum queries or allowed rereads.

This is an actual-row recognition certificate for one final prefix, not a total correct-row classifier, arbitrary row reconstruction or an infinite Gilbreath bound.
