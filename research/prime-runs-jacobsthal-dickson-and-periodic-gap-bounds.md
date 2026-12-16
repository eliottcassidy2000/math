# Upper bounds for prime runs: Jacobsthal, Dickson, and periodic gap words

I distinguish a *run of consecutive primes* with every prime gap ≤2B from an arbitrary increasing tape with positive half-gaps ≤B. The wheel removes possible vertices, not only possible phases. The transfer below gives unconditional upper bounds for actual primes and an exact conditional description of which of the wheel bounds can be attained.

## 1. Exact inverse Jacobsthal description of the first wheel cutoff

Let P(y) be the product of primes ≤y. On its cyclic list of reduced residues let J(y) be the maximum gap, the Jacobsthal function of P(y). Define L_B(y) to be the largest number of residues in a connected arc when gaps larger than 2B break the cycle. If there is no break, set L_B(y)=∞, meaning infinitely many vertices can be taken in the periodic lift.

Every increasing chain through the wheel with steps ≤2B must stay within one of those arcs. Conversely the consecutive reduced residues in such an arc attain its size. This is exact for a wheel, even if one allows chains to skip residues: skipping cannot cross a larger forbidden gap. In particular
```
L_B(y)<∞ iff J(y)>2B;
if finite, L_B(y)≤φ(P(y)).
```
By CRT the maximal length of a block of integers all having a prime factor ≤y is J(y)−1. The first wheel guaranteeing any finite bound for all 2B-capped runs is therefore **precisely S(2B)** in [Erdős #929](https://www.erdosproblems.com/forum/thread/929), the least prime cutoff admitting a covered block of length 2B. An initial prime ≤y is an exception to the wheel, so the unconditional prime-run bound for arbitrary starting positions is L_B(y)+π(y); if the first prime is >y it is L_B(y). Exactly the same upper bound applies with additional Gilbreath restrictions.

For the wheel through 17 the exact L_B values at B=1,...,8 are 2, 6, 19, 42, 94, 235, 401, 696. These are finite **upper bounds for runs starting above 17**, not all experimentally attained maxima. A check of actual consecutive primes through 2,000,000 starting above 17 gives the corresponding run records 2,6,17,23,25,38,92,92. Thus the first two wheel upper bounds in this example are attained unconditionally, whereas the others remain just upper bounds. The sharp bounds for cap-and-difference-constrained branches need their own state graph rather than this graph with no gap marks.

The [Ford–Green–Konyagin–Maynard–Tao covering bound, (1.2)](https://arxiv.org/abs/1412.5029) supplies J(y)−1 ≫ y log y log₃ y/log₂ y. Combined with log P(y)=(1+o(1))y it gives the unconditional uniform upper bound
```
# consecutive primes in such a run
  ≤ exp(O(B log₂ B / (log B · log₃ B)))    (B sufficiently large).
```
The first viable cutoff reduction is an equivalence of wheel problems, not a solution of #929. For example, a general wheel break at y≤B^(1−ε) for arbitrarily large B would contradict #929's proposed lower bound on S(2B). Improving the **component length at a viable wheel** or using the prescribed difference word need not contradict it.

## 2. What Dickson would identify exactly

For any translation-invariant constraint on a positive fixed finite sequence of gaps, the following implication holds under Dickson:
```
admissible finite offset pattern  ⇒  infinitely many realizations as consecutive primes.
```
The consecutive clause is important. Give each omitted offset between the first and last offsets its own distinct auxiliary prime larger than the entire span. Enforce that those omitted offsets are divisible by their assigned primes via CRT. No selected offset is divisible by any auxiliary prime since the offsets differ by less than these primes. On the resulting progression the selected linear forms are admissible: at the auxiliary primes they are all nonzero, and at any other prime the progression step is invertible. Apply Dickson to the selected linear forms and take the start large enough that the omitted values are composite. This also preserves any prescribed conditions on gaps invariant under translation.

Consequently for fixed B, after choosing one wheel break and bounding the length, maximum late-start prime run equals maximum finite all-prime admissible B-capped pattern under Dickson. The pattern maximum is computable by finite enumeration: length is bounded by L_B(y), gaps have finite choices, and a pattern of n vertices need not be tested at primes >n. Conversely any actual run above L_B(y)+y is admissible, since any prime that could be exhausted is at most its length. Small-start exceptions are a separate finite problem. A concrete conditional lower bound is S(2B)−1 vertices: below the first breaking wheel take that many consecutive reduced residues with permitted gaps; larger primes cannot be exhausted by that number of vertices.

This makes the distinction in the [alternating-unit Dickson construction](https://github.com/eliottcassidy2000/math/blob/06424be0aab4801769995ef654e8559882c96749/research/gilbreath-alternating-unit-band-sharp-primorial-and-dickson.md) precise: a fixed cap has a finite absolute upper bound, while arbitrarily long admissible unit-difference runs without a fixed cap forbid deducing a universal upper bound from wheel admissibility alone.

## 3. A logarithmic upper bound when the named gap word is periodic

Suppose a run's **actual** half-gaps repeat with period r and each is ≤B. The sum of the first r ordinary gaps is S≤2rB. Take the vertices of the first phase, which are an arithmetic progression of t=floor((n−1)/r)+1 terms with step S. If its starting prime exceeds t, every prime q≤t must divide S: otherwise the first q terms exhaust the q residues and a term greater than q would be divisible by q. Therefore P(t) divides S. It follows that for fixed r and large B the run has at most (1+o(1))r log(2rB)+O(r) vertices under the stated starting condition. Without that condition, using the primes q≤t/2 still works because there would be two different multiples of q; the leading bound becomes 2+o(1) instead. Neither bound assumes Dickson. A periodic **sign word** need not give periodic **gaps** if its net drift is nonzero, so it is not entitled to this estimate.

This unifies the periodic part of the [alternating two-lane gap analysis](https://github.com/eliottcassidy2000/math/blob/06424be0aab4801769995ef654e8559882c96749/research/gilbreath-alternating-unit-band-sharp-primorial-and-dickson.md) and the [four-phase forced rail](https://github.com/eliottcassidy2000/math/blob/ad3e74f61f65d9709dbd1c4caaa6c6bb8dd90fcc/research/gilbreath-wheel15-forced-four-phase-rail-prime-cutoff.md): one lane already proves an upper bound, while the other lanes supply stronger finite exclusions. It also clarifies what another conjecture could buy: improving the **realization** step uses Dickson, improving a **wheel obstruction** uses Jacobsthal or a more restrictive state graph, and bounding **uncapped actual prime runs** needs input beyond admissibility.

## Wheel replay
```javascript
const Q=510510, mask=new Uint8Array(Q).fill(1);
for(const p of [2,3,5,7,11,13,17])for(let i=0;i<Q;i+=p)mask[i]=0;
const u=[];for(let i=0;i<Q;i++)if(mask[i])u.push(i);
const gaps=u.map((v,i)=>(i+1<u.length?u[i+1]:Q+u[0])-v);
const caps=[];
for(let B=1;B<=8;B++){
 const j=gaps.findIndex(g=>g>2*B);if(j<0)throw Error("no break");
 let t=1,M=1;
 for(let r=1;r<=gaps.length;r++){
  if(gaps[(j+r)%gaps.length]<=2*B)t++;else t=1;
  M=Math.max(M,t);
 }
 caps.push(M);
}
if(caps.join()!=="2,6,19,42,94,235,401,696")throw Error(caps);
```
