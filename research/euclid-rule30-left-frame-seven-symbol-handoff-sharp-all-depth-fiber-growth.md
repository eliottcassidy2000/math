# Rule 30 wall fibers: the polynomial prefactor is sharp at every fixed depth

Closes the open all-depth prefactor question in [the corrected initialized multistep fiber paper](https://github.com/eliottcassidy2000/math/blob/87a03e5de7a55a9e876a8c418db482b2a7c3873c/research/euclid-rule30-left-frame-multistep-rare-fiber-cubic-pole.md). The map is the fixed-width left frame with a prescribed zero wall at each iteration. For k≥1 fixed and width w→infinity, write B_k(w) for the number of output words with between 1 and 4^k−1 actual k-step prehistories. Then
[
\boxed{B_k(w)=\Theta_k(w^{k-1}\lambda^w)},\qquad \lambda^3-\lambda^2-2=0,\quad\lambda>1.
]
The all-depth upper bound was proved by the reset renewal. The new lower bound uses a single finite two-level handoff certificate, not an ever-growing multiplicity automaton or heuristic independent-stage assumption.

## The handoff lemma

The one-layer reverse state rule on 0,1,2,3 is G_y(a)=2(y XOR [a≠0])+floor(a/2), with emitted bit the high bit of G. Define C as the ordered pairs whose unordered version is one of 01,02,03,12. This is the primitive critical component of the still-distinct pair automaton, with word growth lambda. For any two inverse trajectories at adjacent layers, assume the upper pair belongs to C and the lower register pair is arbitrary (16 ordered possibilities). There is a word of length at most **seven** that makes the upper pair equal for the first time on its final bit, and puts the lower pair in C at that same instant.

There are 8·16=128 cases in this finite certificate. Counts by shortest handoff length 2,3,4,5,6,7 are respectively 20,48,38,18,2,2. The two hard cases are upper pair (1,2) or (2,1), lower pair (0,0); the shortest word 1000100 merges both upper states to3 and leaves lower states (0,1) or (1,0), respectively. Thus the universal seven is sharp in this interface model. The recurrence below proves the entire finite lemma by BFS with exact states and stops on any premature upper merge.

```js
const G=(y,s)=>((y^+(s!==0))<<1)|(s>>1);
const live=(a,b)=>[3,5,9,6].includes((1<<a)|(1<<b));
const step=(s,y)=>{
 let a=s&3,b=s>>2&3,c=s>>4&3,d=s>>6&3,A=G(y,a),B=G(y,b);
 return A|(B<<2)|(G(A>>1,c)<<4)|(G(B>>1,d)<<6)
};
let hist=Array(8).fill(0),hard=[];
for(let s=0;s<256;s++)if(live(s&3,s>>2&3)){
 let q=[[s,""]],seen=new Set([s]),ans=null;
 for(let i=0;i<q.length;i++){
  let [t,w]=q[i],a=t&3,b=t>>2&3,c=t>>4&3,d=t>>6&3;
  if(a===b){if(live(c,d)){ans=w;break}continue}
  for(let y=0;y<2;y++){
   let v=step(t,y);if(!seen.has(v)){seen.add(v);q.push([v,w+y])}
  }
 }
 if(ans===null||ans.length>7)throw Error("handoff");
 hist[ans.length]++;if(ans.length===7)hard.push([s,ans]);
}
if(hist.join()!=="0,0,20,48,38,18,2,2"||JSON.stringify(hard)!==JSON.stringify([[6,"1000100"],[9,"1000100"]]))throw Error("census");
```

## Lift the same certificate through every stage

Choose two actual terminal tuples differing only in their first-layer terminal state, 00 and11; set the other original terminal guesses in both tuples to zero. Apply the corrected staggered initialization (the effective downstream states may differ, and are not assumed uniform). The first pair is in C.

After layers 1,...,j−1 have merged, any desired input stream to layer j is implementable uniquely and causally by the external word, because the common earlier-layer stack emits the input bit XOR a function of its previous states. Starting in C at layer j, there are at least c lambda^m words of every length m that keep the pair in C throughout, with common c>0 for the finitely many ordered starting states. This is the ordinary primitive matrix lower bound on the unordered pair graph (orientation is irrelevant for survival). The arbitrarily changing deeper states impose no constraint during this block.

At the end of that block, for j<k use the deterministic shortest handoff from the lemma, depending on the two adjacent *actual* register pairs. The first merge at layer j then occurs exactly on the final handoff bit, and layer j+1 immediately starts in C. No earlier merged pair can separate again. Deeper states are free to evolve as they please. This is the crucial recursive closure, rather than a multiplication of unrelated finite counts.

At the last layer take at most three extra bits to reach pair 03. Drive its incoming stream by zeros until the target width. One member at 00 emits zeros, the other at11 remains11. All preceding layer pairs are already merged; deepest incoming zeros force their shared state to zero working backwards two steps per layer. After at least 2k such bits one actual terminal tuple passes every wall check while the other fails the deepest check. Thus the resulting output is genuinely a partial fiber of the actual zero-wall map, not merely an ambiguity among free registers.

## Count distinct words, not decompositions

Put n=w−7(k−1)−(2k+3) and assume w is large enough that n≥0. For every weak composition m_1+...+m_k=n, perform the above k active blocks with lengths m_j, the k−1 handoffs, then the terminal repair; use the remaining bits for the zeros. The budget guarantees at least 2k zeros after reaching pair03. For a fixed composition there are at least c^k lambda^n distinct choices of active words; causal invertibility and deterministic handoffs make these choices produce distinct top words.

Different compositions can yield the same top word, but with bounded multiplicity. Replay the same two initialized terminal tuples on that word. The first equality at each successive layer after the previous merge is read directly from the trajectories. Hence each first k−1 active length is determined up to the at most seven possible handoff lengths; the final active length is fixed by the sum n. Once the composition is known, the active words are read uniquely. Thus multiplicity is at most 7^(k−1), uniform in width. It follows that
[
B_k(w)\ge \frac{c^k}{7^{k-1}}\binom{n+k-1}{k-1}\lambda^n
=\Omega_k(w^{k-1}\lambda^w).
]
Together with the earlier renewal upper bound this proves the theorem. In particular the real dominant singularity of the rational partial-fiber generating series at each fixed k has precisely pole order k (finite-state rationality plus this sharp nonnegative coefficient growth). Uniform growing-depth constants are a separate problem.

The same argument gives a transfer mechanism between the two phenomena that appeared separately at low depth: the one-layer cubic recurrent pair structure supplies each exponential factor; the interface handoffs supply all weak compositions of the delayed synchronization time. They are not merely independent clocks.

## Three archive connections

- [S154 mixed-prefix orbit removing the 7·13² obstruction](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/session154_gadgets_20261103/full_prefix/NOTE.md): a finite reachability certificate with the *actual* hidden state is stronger than isolated marginal coverage. Here 128 cases give a uniform handoff instead of separately proving later-stage rate.
- [S185 three-state unit gate](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/session185_proof_frontiers_20261104/alternative/PROOF.md): local unit transitions do not automatically compose under arbitrary module substitution; the new proof explicitly establishes closure for each pair of adjacent layers with arbitrary downstream states.
- [S251 fixed-core two-flank inverse](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/session251_creative_completion_20261111/SYNTHESIS.md): a fixed small carrier supplies a general recursive mechanism and requires counting genuinely distinct images, not just presentations. Our finite handoff is repeatedly reusable, and the first-merge timestamps bound the ambiguity of the presentations.

This is a theorem for a fixed left-padded Rule 30 frame. It does not establish any statistical or nonperiodicity property of the single-impulse center and does not solve Gilbreath or Chan–Pak.
