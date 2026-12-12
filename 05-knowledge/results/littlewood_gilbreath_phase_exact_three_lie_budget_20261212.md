# Three adversarial lies on a repeated-root phase cost exactly 259 reads

The length-128 order-85 parity phase has **exact adaptive budget 259** for three wrong replies, versus **448 fixed reads**. More generally write C(2P,k) for the binary cyclic finite-difference phase code, P a power of two. For P≤k<3P/2, the exact adaptive three-lie budget is **4P+3**. For P≤k<11P/8 the two-lie budget is **3P+2**, generalizing [Lagrange's exact order-85 result](https://github.com/eliottcassidy2000/math/commit/54a73d40d9528f38e5646facb8166a125a063437). Repeated coordinate reads are permitted and counted. This concerns recovery of a valid phase with adversarial read errors, not testing random noise or new prime-gap exclusions.

## The two visible layers

Write b=k−P and let v_i=w_i+w_(i+P) be the opposite-pair XORs. Since (S−1)^P=S^P−1, a valid 2P-word is exactly an arbitrary first half with opposite-pair XOR word in C(P,b). In particular, any opposite pair can be flipped without changing validity. The syndrome can also be taken as the coefficient polynomial modulo (T−1)^(2P−k), as in [the repeated-root parity-check formalism](https://doi.org/10.1109/18.75249). Its singleton columns are nonzero, and two are equal exactly when their positions differ by P for k<3P/2: the first nonzero coefficient of (1+u)^d−1 is at degree 2^v₂(d), and the divisor degree 2P−k is strictly greater than P/2 and at most P. Every codeword has even parity.

For b<P/2, a nonzero word of C(P,b) has weight at least four: the two halves coincide, and their half-word has even parity if b>0. For b<P/4 the bound strengthens to eight (repeat four identical proper-code blocks). At P/4≤b<3P/8 the weight-four supports are precisely the disjoint residue quartets modulo P/4. In this range C(P,b) repeats twice a word of C(P/2,b), where the two equal singleton syndromes are opposite P/4-apart positions by the preceding valuation calculation. Thus the only weight-four supports in the repeated word are exactly those quartets. Order 85 has P=64 and b=21.

## Exact fixed budget for every e≥1 in this range

The total multiplicity on each opposite pair must be at least 2e+1, or the two corresponding valid words have a possible common reply. Read one half e+1 times and the other e times. A nonzero difference with zero pair-XOR changes at least one entire pair. A nonzero difference with nonzero pair-XOR touches at least four effective sites, giving at least 4e≥2e+1 changed reports. Hence the optimum is P(2e+1) for P≤k<3P/2.

## An unrestricted adaptive lower bound

Restrict the hidden word to equal halves, so the P opposite pairs are P independent bits and querying either endpoint reads that bit. On the all-zero truthful transcript, every pair needs at least e+1 reads or a singleton pair flip could mimic it using at most e lies. Locate the query on which the last pair first reaches e+1 reads: this index is at least P(e+1). Change its reply to one. Answer all future queries to that pair by one, and all other queries by zero, until a total of e ones have been supplied. Both the all-zero word and the word with that pair flipped remain possible, with respectively at most e and exactly e lies. One more query is still necessary. Consequently every adaptive strategy costs at least P(e+1)+e, including those that decide their initial bank adaptively.

## Matching three lies in three follow-ups

Read each coordinate twice. Call a coordinate *split* if those reads disagree. Each split spends exactly one lie there, and a wrong unanimous coordinate spends two.

* **No splits.** The unanimous word is correct or has exactly one erroneous coordinate. Its nonzero syndrome identifies an opposite pair. The two candidates have each already spent two lies, so three reads of one differing coordinate give a truthful majority.
* **One split at h.** Fill h to make an even tentative word W. The true word is W or toggles h and one other, unanimous coordinate. If W has nonzero syndrome, that other coordinate has a specified singleton syndrome, so there are at most two candidates and each has already spent all three lies. One distinguishing read is truthful. If W has zero syndrome, the only possible alternate toggles h and its opposite. W may still lie twice, but the alternate cannot lie again. Read h three times: three alternate replies identify the alternate; any W reply identifies W.
* **Two splits.** No unanimous coordinate can be wrong. The two missing coordinates can have at most two valid completions, and any nonzero difference is supported on both. One lie remains, so three repeats of a separating coordinate suffice.
* **Three splits.** Both sides of each split spent one lie in total per split, and there are no further lies. Read each of those three positions once.

This attains 4P+3 with no assumption on the weight-four codewords of C(P,b).

## Two lies: a shorter bank, and why quartets are enough

Read the first half twice and the second half once. Two splits use both lies, so re-read both. With one split h, fill it to get an even tentative word. A nonzero syndrome forces a change at h and at one second-half site (all other doubled sites agree); that site is unique because singleton syndromes are distinct within a half. With zero syndrome the only alternate flips the opposite pair of h. The even tentative candidate has one lie left; its alternate has none. Two repeated queries at a differing site separate them.

If no doubled site is split, an odd syndrome requires exactly one coordinate change, with two possible locations in an opposite pair. One candidate has one lie left and the other none, so again two repeated queries suffice. A nonzero even syndrome requires precisely two second-half changes and has no remaining lie. Two such corrections with the same syndrome differ by a weight-four opposite-XOR word. For b<P/4 there is no such word; for P/4≤b<3P/8 the disjoint quartet rule allows at most one rival correction, which one truthful query distinguishes. This attains 3P+2 in the stated range; no claim is made for larger b.

## Replay

The script translates the true word to zero (linearity), enumerates every possible pattern of first-pass wrong counts per coordinate, and finds a decision tree with at most the stated number of follow-ups. Per-coordinate counts suffice because the proof does not depend on the order of initial replies at a coordinate. Candidate phases are generated by syndrome and retained only when their exact number of spent lies is within budget. Counts are 8,321 initial count patterns at two lies and 366,017 at three; 256 and 448, respectively, require the full follow-up depth for these initial banks.

```js

function audit(e,exhaust){
 const P=64,N=2*P,D=43;
 const H=Array.from({length:N},(_,i)=>Array.from({length:D},(_,j)=>!(j&~i)?1n<<BigInt(j):0n).reduce((a,b)=>a^b));
 const w=Array.from({length:N},(_,i)=>e===2&&i>=P?1:2);
 const cases=new Map;
 function prepare(S=[],z=0n,j=0){
  if(!cases.has(z))cases.set(z,[]);
  cases.get(z).push(S);
  if(S.length<e)for(let i=j;i<N;i++)prepare(S.concat(i),z^H[i],i+1);
 }
 prepare();
 function depth(C,h){
  if(C.length<=1)return true;if(!h)return false;
  const Q=[...new Set(C.flatMap(([v])=>v))].filter(i=>C.some(([v])=>!v.includes(i)));
  for(const i of Q){
   if([0,1].every(b=>depth(C.map(([v,c])=>[v,c+Number(v.includes(i)!==Boolean(b))]).filter(([,c])=>c<=e),h-1)))return true;
  }
  return false;
 }
 let n=0,need=0,maxCandidates=0;
 function verify(F){
  const one=new Set(F.filter(([i,k])=>2*k>w[i]).map(([i])=>i)), r=F.reduce((x,[,c])=>x+c,0);
  const P=[...one],sy=P.reduce((x,i)=>x^H[i],0n),M=new Map(F);
  let C=[];
  for(const S of cases.get(sy)||[]){
   const X=new Set(P);for(const i of S){if(X.has(i))X.delete(i);else X.add(i);}
   let cost=r;for(const i of X)cost+=w[i]-2*(M.get(i)||0);
   if(cost<=e)C.push([[...X],cost]);
  }
  if(!C.some(([S])=>!S.length)||!depth(C,e))throw Error([e,F,C]);
  if(!depth(C,e-1))need++;
  n++;maxCandidates=Math.max(maxCandidates,C.length);
 }
 if(exhaust){
  function go(F=[],r=0,j=0){
   verify(F);for(let i=j;i<N&&r<e;i++)for(let c=1;c<=Math.min(w[i],e-r);c++)go(F.concat([[i,c]]),r+c,i+1);
  }
  go();
 }
 return {n,need,maxCandidates};
}
console.log([audit(2,true),audit(3,true)]);
```
