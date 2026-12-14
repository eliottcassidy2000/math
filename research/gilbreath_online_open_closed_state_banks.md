# Online Gilbreath prediction with two independently biased banks

This extends the [fair-parity online threshold](https://github.com/eliottcassidy2000/math/blob/221cda6704dc444b3ca4ee96242f54ef934be433/research/gilbreath_uniform_online_prediction_state_threshold.md), using the open/closed split from the [full rectangular cut](https://github.com/eliottcassidy2000/math/blob/ba4ad8714d3057f06119bbcdf2837fc4f8774def/research/gilbreath_full_rectangular_cut_biased_parity_exact_20261214.md). The task here is not a rank factorization: a deterministic predictor updates using only its state and the reported observation, and must predict the next law within TV ε after every attainable prefix. Time-dependent updates and predictions are allowed.

Let p=P(X=1), q=P(X=2|X even), both strictly between zero and one. Put

    A = (1−p)|1−2q|/2,       B = |1−2p|/2.

**A uniformly bounded state count is possible if and only if ε≥max(A,B)**, and then two states suffice. More precisely, when ε<B the exact required width at time N≥1 is 2^(N+1)−1 if ε<A, and 2^N if ε≥A. These lower bounds already follow from predictions through observation 2N. When p=1/2 and ε<A, the exact width is 2^N+1 for ε<min(q,1−q)/4, and 2^N otherwise. Thus the closed fair state can sometimes be folded into one existing live state with no extra memory, even at a precision that prevents merging any two live histories.

## Two offset tests, one common-zero continuation

For all histories, the edge parity is the Pascal transform of the raw parity. If the observed parity history is nonzero, the gate has closed and the next output is always a bit. If it is zero, the history lies in {0,2}^N, and the conditional even output is governed by the divided Pascal tape. Given an observed history, the offset for either available binary tape is the hypothetical raw bit obtained by appending binary output zero and inverting Pascal. The next bit in that coordinate is the offset XOR a fresh raw bit. Use parity in the closed case, and divided bits conditional on fresh even parity in the open case.

Given two different words of length N in either coordinate, append common reported zeros. Among the next N offsets, some differ: the matrix binom(N+i,j) for 0≤i,j<N is unitriangular after forward differences (replace row i by its i-th forward difference at N). All these common reported zeros have positive conditional probability. In the parity coordinate, an offset disagreement separates the next odd probabilities by |1−2p|, so for ε<B **all nonzero parity histories require distinct states**, and none can share with an open history, whose parity word is zero. Every nonzero parity word is attainable. In the divided coordinate, two even histories with different divided words give TV separation (1−p)|1−2q| when their offsets disagree, so for ε<A all even histories are distinct. For both arguments a merged deterministic state remains merged under common observations; the separation is measured after the continuation, not averaged against its probability.

The exact targets in the ε<B regime now follow by counting. The closed bank can be represented exactly by its observed parity word. The open one can be represented exactly by the divided word if ε<A, or by one state predicting the midpoint of its two next laws if ε≥A. When an observation closes the gate, the earlier parity word is all zero, so the collapsed open state can still initialize the closed parity word. If ε≥A,B, predict each bank's midpoint and store just whether the gate is open. These upper bounds match the claimed counts and give the uniform boundedness criterion.

## The fair closed-bank merger

If p=1/2, every closed history has the same fair law on {0,1}. The smaller possible next mass on height two in the open bank is min(q,1−q)/2. Below half that mass no open state can also describe a closed history, so one extra state is necessary.

At or above half that mass (but still below A), merge the closed state with the single open history that forever gives the smaller mass under successive reported zeros. If q≤1/2 it is the all-zero history; if q>1/2 it is the history beginning with a 2 followed by zeros, whose divided word has only its index-zero bit set. Its inverse-Pascal next offset is constant, since binom(t,0)=1. Attach the midpoint between this special open next law and the closed law. The merged update is well-defined: a 0 stays special or closed, a 1 closes both, and a 2 is only possible from the open side and can therefore send the updater to that exact extended even history. This is a valid online merge, not only a one-cut proximity argument.

None of these results impose an iid model on actual prime gaps. Approximation of the unconditional generated process and randomized mixtures of forecast states are different tasks.

## Replay

```js
function parity(t,h){let x=0;for(let j=t;;j=(j-1)&t){x^=(h>>>j)&1;if(j===0)return x;}}
let checks=0;
for(let n=1;n<=12;n++)for(let d=1;d<(1<<n);d++){
 if(!Array.from({length:n},(_,i)=>parity(n+i,d)).some(Boolean))throw Error("offset collision");
 checks++;
}
if(checks!==8178)throw Error("count");
for(const q of [0.1,0.25,0.5,0.75,0.9])for(let n=1;n<=12;n++){
 const h=q<=0.5?0:1; // divided word all zero or initial 1 then zeros
 if(parity(n,h)!==(q<=0.5?0:1))throw Error("special history");
 const low=(q<=0.5?q:1-q)/2;
 if(low>Math.max(q,1-q)/2)throw Error("distance");
}
```
