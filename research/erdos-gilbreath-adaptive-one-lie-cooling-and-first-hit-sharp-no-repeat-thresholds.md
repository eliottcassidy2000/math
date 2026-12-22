# Adaptive one-lie XOR certificates for Gilbreath spill cooling and exact first hit

Dec 22 2026. Free parity-cone model only: after fixing earlier raw edge, the triangular Pascal map parametrizes all binary spill words. This extends Parmenides's fixed one-lie budget and [Heraclitus's exact first-hit fence](https://github.com/eliottcassidy2000/math/blob/6057801bf7a838401ffd4f7e636e07ca6b46e85e/research/heraclitus-gilbreath-sliced-quadratic-cooling-exact-linear-query-fences.md). A query is one arbitrary binary linear form of the word; one answer may be false; the protocol may adapt its queries. We certify a specified actual valid target under every allowed false answer, and never certify any invalid input under the same fault budget. Other valid inputs may be rejected. Query choices can be tailored to the specified target. This is certificate complexity, not a universal decision algorithm or a primality-based model.

## Sharp results (dimension at least 3)

For length n target word with weight exactly W, certifying cooling by n means weight≥W. First cooling at n additionally requires that the final bit is1 and preceding weight W−1. Let
```
d_endpoint=W;
d_first=max(W,n−W+1).
```
Then:
- With one lie and repeats allowed, optimal adaptive budget is **d+2**, for either property.
- With one lie and distinct full-word XOR queries, endpoint budget is still **W+2** if n>W (there is an actual zero slot); for n=W it is W+3.
- With one lie and distinct full-word XOR queries, exact first-hit budget is **d_first+3**, even if arbitrary queries outside the natural certificate span are allowed.
- With one lie and one flagged erasure, if repeats allowed, the exact adaptive budget increases by one, to d+3 (erase first query for the lower bound; reissue erased query for upper). This note does not determine the general distinct-query budget with both faults.

|length n|ones W|adaptive endpoint, distinct or repeat|fixed one lie endpoint|first-hit d|adaptive first, repeat|adaptive first, distinct|fixed one lie first|
|---:|---:|---:|---:|---:|---:|---:|---:|
|135|59|61|66|77|79|80|84|
|150|62|64|69|89|91|92|96|
|152|67|69|74|86|88|89|93|
|216|107|109|114|110|112|113|117|

The last row is Hadamard's genuine 216-entry spill requiring 107 decrements. The middle records are independently checked in the [genuine four-million scan](https://github.com/eliottcassidy2000/math/blob/aca402bf0fc127fb80f9c47e0b4cbb31e425be40/research/erdos-gilbreath-genuine-four-million-parity-tail-record-and-sliced-reed-muller-cooling.md). Fixed d+ceil(log2(t+1)) is the shortened Hamming-code sphere bound (t minimal satisfying 2^(t−d)≥t+1).

## 1. Certificate dimensions and adaptive lower bound

Normalize every report by the target value, so honest reports are zero. Endpoint invalid inputs contain the entire nonzero part of the d=W-dimensional deletion-only subspace, i.e. varying the occupied slots only. For first-hit, varying the final bit and any subset of the larger of the two prefix shores gives a d=max(W,n−W+1)-dimensional subspace all of whose nonzero inputs are invalid: in one shore only, changes in prefix weight cannot cancel. A no-lie first-hit certificate of rank d pairs opposite prefix bits and checks their XOR, fixes all unpaired bits and the final bit. Every completion satisfies constant prefix weight and final1. Any affine completion of dimension >n−d is impossible: the direction projects injectively onto both prefix shores, since a change supported in just one shore changes weight.

Restrict an arbitrary adaptive protocol to the above all-invalid nonzero subspace. On the honest all-zero transcript of length t, linear response matrix must have rank d and distance at least two: a nonzero codeword of weight≤1 could mimic honest via at most one lie. Thus t≥d+1. Suppose its worst target budget is only d+1. The code on the honest branch has length d+1 and dimension d, minimum distance≥2, hence is exactly the even-weight code. Choose any previous position j and the last position t. Its codeword e_j+e_t is realized by a nonzero invalid input. Target can lie only at the last answer, producing e_t. The invalid input lies only at j and produces the identical transcript, therefore exactly the same queries including the last one. The protocol cannot accept the target there and reject that invalid input. Contradiction. So d+2 is necessary, even for adaptive queries that change after a lie.

## 2. Achieve d+2 with repeats

First query the d certificate basis entries. Write b for normalized replies.
- Weight>1: reject (this cannot occur on target).
- b=0: query parity of all d basis entries. If zero, certify. If one, repeat that same parity, certify only if zero. On this latter actual target path the first parity lie is spent. Any nonzero candidate syndrome has at least one discrepant singleton; if singleton weight1 it forces both parity answers to be one, and larger weight already exceeds budget.
- b=e_j: ask two new forms e_j+e_k and e_j+e_l for distinct k,l≠j. Certify only if both zero. A candidate syndrome e_j has two new true ones, too many lies; e_j+e_i already spent a lie on the singleton bank and at least one new response is one. All other nonzero syndromes are incompatible with the initial bank within one lie.

This decides whether the certificate syndrome is zero robustly. Every invalid word has nonzero certificate syndrome.

For distinct queries, in the b=0 and parity=1 branch replace the repeated parity by two **proper nonsingleton subsets** whose union contains all d basis positions. Both must say zero. This gives upper d+3 with no duplicate row. In endpoint model when n>W, improve to W+2 without repeating: instead of repeating the all-support parity, add any actual zero slot to it. Every invalid word still compatible with the initial all-zero singleton transcript has exactly one occupied-slot deletion, so cannot have any addition at zero slots (else weight≥W). It therefore returns the same true parity on the modified distinct probe. Actual target zero slot is also zero. This removes a full repeated query without losing any invalid competitor. Distinct rows are meant literally as full-word forms, not a prohibition on reusing a coordinate in different forms.

## 3. Exact first-hit distinct-query lower bound d+3

Let m=n−d be max dimension of any affine valid completion, as shown above. Consider the first prefix on the honest path that is already a valid one-lie certificate. If the worst target budget were d+2 and this prefix had length d+2, its preceding prefix admits some invalid input within one discrepancy, yet the full honest prefix excludes it. The invalid input must have exactly one previous discrepancy and a true final answer 1. Thus the target lying at final answer and this input lying at the previous discrepancy collide, contradiction. Hence the first honest certificate must have length d+1.

Its full-word response matrix A has rank at least d (also after removal of any row). It cannot have rank d+1: then all unit syndromes are reachable, and their affine fibers, as well as kernel (zero syndrome), must be valid under one lie. The final-bit functional vanishes on each of these fibers in normalized coordinates. Since units span the entire image, this would imply final-bit functional zero on the whole word space, impossible. Thus rank d and the image is exactly the even-weight code, because every d-row deletion must still have rank at least d (the sole dependence uses every row). K=ker A has dimension m.

On the target branch that lies in final answer t=d+1, exactly one more query l is allowed. Consider each codeword e_t+e_j. Its preimage coset contains some invalid input: if entire coset were valid together with K, they would form a valid affine (m+1)-space. At least one such coset is completely invalid, because the final-bit functional is nonzero on the quotient and these d codewords form a basis. Its preimage contains all K directions and final bit wrong. To eliminate every invalid input in this coset the final query l must take value1 throughout it, forcing l to vanish on K. For each other e_t+e_j coset, l must be1 on its invalid member as well. As these syndromes form a basis, this forces l to be precisely the t-th row of A, not merely equal on the target support. That repeats the final query, prohibited. Thus no distinct-row strategy with d+2 exists. The d+3 construction in section2 achieves the optimum.

The identical argument with endpoint n=W uses K=0, all nonzero words invalid, and gives W+3 distinct-row necessity. Cancellation by actual zero slots is what makes endpoint n>W different.

## Sources recombined
- [October Session86 norm-port partner-query exact costs](https://github.com/eliottcassidy2000/math/commit/b53db5119dec216bde6fd3851cce1b2aca6f76b7): distinguish a promised marked query model from unrestricted simultaneous probing.
- [March regular tournament distance-three code versus geometric 24-cell](https://github.com/eliottcassidy2000/math/commit/8a6f26b46423a282bf12dc01ab5af49844444840): Hamming separation and a shape coincidence are different claims.
- [October canonical Collatz root-switch padding audit](https://github.com/eliottcassidy2000/math/commit/edb11c711941905402d208f65a9a1f6f3d3cd17b): distinguish a true root switch from a padded representative; here the extra zero-position padding needs an actual validity argument.
- Parmenides's fixed-one-lie bank and Heraclitus's first-hit dimension directly motivate asking which part of the apparent extra precision can be paid adaptively.

## Exhaustive small-instance audit

All 321,144 word/fault/target/protocol combinations through n=9 checked. This checks no false certificates, all target fault branches, upper budgets, and distinctness. General lower proof is above. Node JS.

```javascript
function par(x){let b=0;while(x){x&=x-1;b^=1}return b}
function run(Q,delta,lie,mode,pad){let used=[],q=0,d=Q.length;let ask=r=>{used.push(r);return par(r&delta)^(q++===lie?1:0)},b=[];for(let r of Q)b.push(ask(r));let ids=b.flatMap((v,i)=>v?[i]:[]);if(ids.length>1)return {ok:false,q,used};let all=Q.reduce((a,b)=>a^b,0);if(!ids.length){if(!ask(all))return {ok:true,q,used};if(mode==="pad")return{ok:!ask(all^pad),q,used};if(mode==="repeat")return {ok:!ask(all),q,used};let z=ask(all^Q.at(-1)),zz=ask(all^Q[0]);return{ok:!z&&!zz,q,used}}
let j=ids[0],others=Q.map((_,i)=>i).filter(i=>i!==j);let a=ask(Q[j]^Q[others[0]]),c=ask(Q[j]^Q[others[1]]);return{ok:!a&&!c,q,used}}
let checks=0;for(let n=3;n<=9;n++)for(let w=1;w<=n;w++){let endpointTarget=(1<<w)-1,firstTarget=((1<<(w-1))-1)|(1<<(n-1)),F=[];let u=w-1,v=n-w,m=Math.min(u,v);for(let i=0;i<m;i++)F.push((1<<i)|(1<<(u+i)));for(let i=m;i<u;i++)F.push(1<<i);for(let i=m;i<v;i++)F.push(1<<(u+i));F.push(1<<(n-1));if(F.length!==Math.max(w,n-w+1))throw Error("dimension");
for(let mode of ["repeat","distinct","pad"]){let E=Array.from({length:w},(_,i)=>1<<i);for(let [Q,target,kind] of [[E,endpointTarget,"end"],[F,firstTarget,"first"]]){if(Q.length<3||mode==="pad"&&(kind==="first"||w===n))continue;let bound=Q.length+(mode==="distinct"?3:2);for(let x=0;x<1<<n;x++){let valid=kind==="end"?x.toString(2).replace(/0/g,"").length>=w:((x>>(n-1)&1)&&x.toString(2).replace(/0/g,"").length===w);for(let lie=-1;lie<bound;lie++){let z=run(Q,x^target,lie,mode,1<<w);checks++;if(z.ok&&!valid||x===target&&(!z.ok||z.q>bound)||mode!=="repeat"&&z.used.length!==new Set(z.used).size)throw Error(JSON.stringify({n,w,kind,mode,x,lie,z}));}}}}
}console.log({checks});
```
