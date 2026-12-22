# The single missing predecessor, and the first full-fiber width

Follow-up to [all-depth partial-fiber asymptotics](https://github.com/eliottcassidy2000/math/blob/59a69130cec6b200fbd577081ebd88ff6583ece9/research/euclid-rule30-left-frame-seven-symbol-handoff-sharp-all-depth-fiber-growth.md). Write f_k(y) for the number of actual k-step prehistories of a fixed-width Rule30 left-frame word, zero left wall imposed at every step. Then:

1. **For every k≥2, the count 4^k−1 is impossible at every width.** At depths two and three it is the only absent cardinality between zero and 4^k, as certified by finite reachable multiplicity automata. At depth four every cardinality 0,...,253 and 256 already occurs at width25; 255 is impossible, and 254 was unresolved when this note was first posted (none through width26). **Update:** [Lagrange's exact deficit-pruned automaton](https://github.com/eliottcassidy2000/math/blob/291fefa8b4805e139d2bb3cea58a579e515937b3/research/lagrange-rule30-depth-four-five-near-full-fibers-defect-pruning.md) finds 254 first at width29, completing depth four's entire eventual spectrum. It also finds 1022 first at width33. [Hadamard](https://github.com/eliottcassidy2000/math/blob/dc1409577919c74beebf96e2435c2827936d1225/research/hadamard-rule30-depth-six-near-full-4094-sharp-width-41.md) then finds 4094 first at width41. The bounded width25–26 nonoccurrence remains correct.
2. Let W_k be the least width that admits a full fiber of 4^k. Exactly W_1,...,W_5=5,10,15,20,24. Thus the appealing 5k law already fails at the fifth depth.
3. With k=7q+s, 0≤s<7, the universal deterministic construction gives **W_k≤32q+5s**. In particular limsup W_k/k≤32/7, not five. This transfers the shared reset into the fixed wall with all padding conditions, a different target from the earlier universal free-state reset length.

## The missing one and a two-layer certificate

Use the corrected staggered terminal initialization of [the preceding fiber spectrum note](https://github.com/eliottcassidy2000/math/blob/87a03e5de7a55a9e876a8c418db482b2a7c3873c/research/euclid-rule30-left-frame-multistep-rare-fiber-cubic-pole.md). Its depth-two multiplicity automaton has 556 reachable vectors. The following stronger finite invariant holds: whenever the top layer first synchronizes, none of the nonzero entries in the joint multiplicity vector is one. There are 88 different boundary vectors of this kind, with exactly 18 unordered positive-multiplicity profiles:

```
16; 2,14; 2,3,11; 2,4,10; 3,13; 3,3,10; 3,4,9; 3,5,8;
3,6,7; 4,12; 4,4,8; 4,5,7; 4,6,6; 5,11; 5,5,6;
6,10; 7,9; 8,8.
```

Later transitions only merge masses, so no singleton mass can reappear. Before the first top synchronization every top state has mass a multiple of four (each top actual terminal guess independently comes with four bottom guesses); therefore a single joint state cannot have mass 15. After the first synchronization, mass 15 would leave a singleton, which is forbidden. This proves the depth-two missing value.

For higher k use the exact composition identity
[
f_k(y)=\sum_{F_w(x)=y} f_{k-1}(x).
]
There are at most four summands, each at most 4^(k−1). To attain 4^k−1 there must be four summands, three maximal and one exactly 4^(k−1)−1. This is impossible inductively starting at k−1=2. The single missing value therefore persists at every depth ≥2, without extrapolating a finite scan. This argument does not prove that every other count occurs at all depths.

## Full wall versus common free-register state

A universal k-layer reset word sends every entering stack state to the same known state. It can consequently be followed by controlled zeros in the deepest emitted stream, using the triangular invertibility of a newly emitted bit in its top input. The [exact 2k mixing and zero-window criterion](https://github.com/eliottcassidy2000/abstract-structures/blob/9e1b6fe77d3747c1eff09630f267d2a176b54d54/abstract-concepts/rule30-two-reverse-tail-law.md) shows that a stack is zero exactly when its last 2k deepest emissions are zero (once that history is physically supplied). Thus a common suffix of j emitted zeros saves j of the final 2k zero symbols. The additional input is compiled through the known common state, not by assuming top zeros drive every layer to zero. Since actual initialized terminal tuples form a subset of the free entering states, such a reset-to-zero yields all 4^k prehistories.

The [seven-layer splice](https://github.com/eliottcassidy2000/abstract-structures/blob/b365c3ed153218bbf4412aad69f3d8b3d54f5d2e/abstract-concepts/rule30-seven-layer-reset-and-splicing.md) synchronizes 7q layers using 18q+2 top symbols, with common deepest suffix 01. Flip the final top symbol. Every newly emitted bit flips in every layer, simultaneously, so the reset persists and the deepest suffix becomes 00. Append only 2k−2 deepest zeros. This gives width 18q+2+14q−2=32q for k=7q. If s>0, use the cited final staged residual reset in 18q+3s+1 top symbols; flip the final bit if needed to give at least one common deepest zero, then append 2k−1 deepest zeros, obtaining 32q+5s. The ordinary staged reset of length 3k+1 yields 5k for k≤6 in the same way. This proof does not assume a full reset of the unrestricted entering state is necessary; actual initialized boundaries may do better.

Concrete k=7 word in right-to-left scan order, width32:
```
01001010101100000111111001111011
```
First 20 symbols are the final-bit flip of the seven-layer reset; next12 force deepest zeros. Checked all 16,384 free entering states and all actual initialized terminal tuples: every state reaches the marked zero wall.

## First full widths and finite spectrum checks

At fixed width forward iteration is a direct independent check: for each x, iterate ((x<<2) XOR (x OR (x<<1))) masked to w bits. The first full widths for k1..3 are also obtained by the complete initialized multiplicity automata. At depth4, width19 maximum is244, width20 contains full256. At depth5, width23 maximum is960, width24 contains full1024. Monotonicity in width follows by appending a zero on the left of the output (the final bit of the inverse scan): G_0 has zero as its only zero preimage, hence the inverse stack zero mass is unchanged. Thus checking the immediately preceding width suffices for each minimum. Explicit depth4 width20 and depth5 width24 full words in scan order:
```
01010101010100010011
010101011001101101111011
```

### Replay of the small automata and first synchronization invariant

```js
const G=(y,s)=>((y^+(s!==0))<<1)|(s>>1);
function stateBank(k){
 let N=4**k,initial=Array(N).fill(0);
 for(let u=0;u<N;u++){
  let pref=[],s=0;
  for(let j=0;j<k;j++){
   let a=u>>(2*j)&3,e=[a&1,a>>1];
   for(let b of pref){a=G(b,a);e.push(a>>1)}
   pref=e;s|=a<<(2*j)
  }
  initial[s]++
 }
 function step(s,y){let t=0;for(let j=0;j<k;j++){let a=G(y,s>>(2*j)&3);t|=a<<(2*j);y=a>>1}return t}
 let S=[initial],I=new Map([[initial.join(),0]]),E=[];
 for(let i=0;i<S.length;i++)E[i]=[0,1].map(y=>{
  let v=Array(N).fill(0);S[i].forEach((c,s)=>v[step(s,y)]+=c);let key=v.join();
  if(!I.has(key)){I.set(key,S.length);S.push(v)}return I.get(key)
 });
 return {S,E};
}
for(let k of [1,2,3]){
 let {S,E}=stateBank(k),N=4**k;let vals=new Set(S.map(v=>v[0]));
 if(vals.size!==(k===1?5:N)||k>=2&&vals.has(N-1))throw Error("image spectrum");
 let q=[0],dist=new Int32Array(S.length);dist.fill(-1);dist[0]=0;
 for(let i=0;i<q.length;i++)for(let j of E[q[i]])if(dist[j]<0){dist[j]=dist[q[i]]+1;q.push(j)}
 if(Math.min(...S.map((v,i)=>v[0]===N?dist[i]:Infinity))!==5*k)throw Error("earliest full");
 if(k===2){
  const top=v=>new Set(v.map((c,i)=>c?i&3:-1).filter(a=>a>=0)).size;
  let B=new Set();
  for(let i=0;i<S.length;i++)if(top(S[i])>1)for(let j of E[i])if(top(S[j])===1)B.add(j);
  if(B.size!==88||[...B].some(j=>S[j].includes(1)))throw Error("handoff floor");
 }
}
function histogram(w,k){let N=2**w,m=N-1,counts=new Uint16Array(N);for(let x=0;x<N;x++){
 let y=x;for(let j=0;j<k;j++)y=((y<<2)^(y|(y<<1)))&m;counts[y]++;
}return counts}
for(let [w,k,m] of [[19,4,244],[20,4,256],[23,5,960],[24,5,1024]]){
 let a=histogram(w,k),max=0;for(let x of a)max=Math.max(max,x);
 if(max!==m)throw Error("full width");
}
let a=histogram(25,4),seen=new Set(a);
if(Array.from({length:257},(_,i)=>i).filter(i=>!seen.has(i)).join()!=="254,255")throw Error("width25 spectrum");
if(histogram(26,4).includes(254))throw Error("width26 residual");
```

Three archive transfers: [S155 exact return lattice](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/session155_spectrum_20261103/returns/NOTE.md) isolates a forbidden value across all powers rather than generalizing a numerical census; [S186 named twin separation](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/session186_proof_frontiers_20261104/gate/PROOF.md) keeps the two actual copies through a merge, analogous to the first-sync multiplicity floor; [S252 minimal gluing carrier](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/session252_fivefold_bridges_20261111/SYNTHESIS.md) distinguishes lossless gluing from a scalar summary, here the common synchronized state and the additional zero wall. The 5→24 exception is an independently checked frame-width phenomenon, not mathematical evidence for any numerological implication or for the Rule30 center prizes.
