# Universal one-lie cooling with a dual-tree basis

2026-12-22, continuing [marked no-reread first hit](https://github.com/eliottcassidy2000/math/blob/ddb392f1e8b3f809b32d433229cfaed5a8bdd6a1/research/nemenyi-gilbreath-first-hit-no-reread-one-lie-exact-d-plus-three.md) and [Hadamard's universal parity depth](https://github.com/eliottcassidy2000/math/blob/47398a320f5a076b03b4e25d880b22b3651e4d38/research/hadamard-gilbreath-universal-threshold-first-hit-parity-budget.md). These are unrestricted binary tapes, not a proof of prime adjacency.

## A basis-sensitive one-lie theorem

Let n>=3 and f be a nonconstant Boolean predicate on the free binary cube. Choose any full-rank initial bank of n physical XOR queries, so in answer coordinates y the bank is the coordinate basis. For a reported vector z let S(z) consist of coordinates i for which f(z+e_i)!=f(z), writing f in answer coordinates. Consider algorithms which read the entire initial bank before any extra queries.

**Exact additional worst-case cost, all-input, distinct physical masks:** two if no S(z) is the full n-set, otherwise three. If rereads are allowed it is always two.

Proof upper: after the bank the true answer vector differs by at most one bit. If S is empty output f(z). Otherwise choose two check masks q,r with both containing S and q intersection r exactly S. If 2<=|S|<n, take q=S, r=S+{one spare}. If |S|=1 and n>=3, use two distinct spares, adding one to each mask. Both checks are new physical masks, since each uses at least two independent basis rows. Check q against reported z. If it agrees, no sensitive initial bit could have flipped, so output f(z). If q disagrees, the one lie has already occurred (at q or in the initial bank); r is therefore honest. Output the opposite value iff r also disagrees. The target label changes exactly when the flipped initial coordinate belongs to both q and r, namely S.

For full sensitivity, q=r=all coordinates works with a reread. For distinct masks use the three checks P (all), P+e_1, P+e_2, whose columns each have weight at least two. Every initial single error yields at least two mismatches and a clean initial bank yields at most one. Distinguish by the mismatch count. Three extras suffice.

Lower: at any z with nonempty S, the truthful z and any sensitive neighboring input with its initial one lie already spent share the reported bank. One additional read cannot distinguish them because the truthful z can lie on that answer. With exactly two extras, the first check must include every sensitive coordinate (otherwise the truthful first extra matches the wrong neighboring input and the last answer can again be lied about). On disagreement, the last check must contain every sensitive coordinate as well, to distinguish all such neighbors from z which spent its lie at the first extra. If S is full, both masks must be P, same physical read. The cost is thus three rather than two for the no-reread full-sensitivity case. This is a rigorous classification of full-initial-bank algorithms, not a universal lower bound of n+2 over arbitrary adaptive bases.

## Endpoint and first-hit

For endpoint threshold wt(x)>=h with 2<=h<=n-1, coordinate sensitivity is either empty, n-h+1 (at weight h-1), or h (weight h), never full. Thus the standard basis attains n+2 distinct adaptive reads.

For exact last-slot first hit f(x)=1[x_last=1 and prefix wt=h-1], with 2<=h<=n-1, standard coordinate sensitivity is full at every true input: its best full-bank algorithm costs n+3 distinct. But a different basis removes that obstruction completely.

Choose the **input flip basis** comprising e_0, all adjacent pairs e_(i-1)+e_i for 1<=i<=n-2 (a path on the prefix), and e_last. The corresponding physical queries are all suffix XORs of the prefix plus the last bit. They are independent. At a true input the prefix has both colors, so a path edge crossing them yields a weight-preserving flip, hence sensitivity cannot be full. At a false input with final bit zero, a prefix flip stays false; at a false input with final bit one, flipping the final bit stays false. Again sensitivity cannot be full. Thus exact first hit has universal n+2 distinct adaptive upper, versus n+3 after coordinate-first reading. No physical probe is repeated. For n=216 this is **218** for both endpoint and exact first hit.

This does not contradict the marked d+3 theorem with d=110: the basis here reads all n independent bits before repairing a lie, whereas that theorem concerns the shorter targeted certificate.

## Universal lower and fixed cost

Any one-lie universal tree of depth D yields an ordinary tree of depth at most D-2: truncate after D-2 queries on truthfully consistent inputs. If any prefix so reached still had two inputs of opposite labels, the final two adaptive answers could not separate them with one lie. On the first of the two answers, if they disagree choose either (consuming one input's lie); on the second choose the truthful answer of that input, which the other can imitate with its unused lie. If the first answers agree, both retain their lies and the same conclusion holds. Thus all remaining truth-consistent inputs have one label. In particular Hadamard's exact 213 noiseless at the 216-slot record gives a lower 215; the new upper is 218, for both.

Fixed XOR banks: for aperiodic f (no nonzero translation preserves it), distinct labels must have answer-code distance >=3, and every nonzero input difference occurs between some opposite-label pair. Therefore the bank is a binary linear injective code of minimum distance 3. The sphere-packing bound requires 2^n(1+m)<=2^m, i.e. m>=n+r where r minimal with 2^r>=n+r+1. A shortened Hamming code using distinct nonzero parity-check columns attains this (recover the whole word). Endpoint and exact hit here are aperiodic for the four records; for endpoint any nonzero translation crosses the threshold by suitable choices of bits inside/outside its support, and for exact weight a nontrivial translation preserving the entire weight slice can only be full complement at the balanced weight, which none of the four prefixes have. All these records require r=8, hence fixed universal one-lie costs 143,160,171,224 for n=135,152,163,216.

## First-hit noiseless lower refinement

For any nonconstant prefix Boolean f, universal parity decision depth of E(x,b)=b*f(x) equals D(f)+1. Upper query b then solve f. Lower restrict b=1 in any decision tree for E. On each accepting transcript the full path span must contain the b coordinate (otherwise a consistent input with b=0 would also be accepted), so at least one query becomes dependent after restriction and can be removed. Every accepting transcript of the restricted tree uses at most D(E)-1 independent queries. Prune all-reject subtrees; maximal remaining depth is achieved by some accepting transcript (a deepest internal node has at least one accepting child). Thus D(f)<=D(E)-1.

For 162 prefix bits, weight70, exact-weight Fourier coefficient numerator at mask size j is [z^70](1-z)^j(1+z)^(162-j). Minimum valuation is 4 and the minimal-valuation support contains all weights except j=3 mod4. Its only nonzero translation period is all-ones: a nonconstant period would yield a weight-two period by swapping two coordinates, which the support lacks. Therefore if the first query is not all-ones, one restriction retains granularity 158, giving lower159. If it is all-ones, the equal parity branch has the same support on the quotient by the all-ones vector (all coefficients pair identically because70 even), with granularity157 and no nonzero period left. One more arbitrary query cannot reduce that granularity on both restrictions; this again yields at least159 overall. Hence **exact first-hit at 163/71 has lower160**, improving the prior159, upper161. This uses the same Krawtchouk/granularity method as [Hadamard](https://github.com/eliottcassidy2000/math/blob/47398a320f5a076b03b4e25d880b22b3651e4d38/research/hadamard-gilbreath-universal-threshold-first-hit-parity-budget.md); see also [Chistopolskaya–Podolskii](https://arxiv.org/abs/1810.08668).

## Replay

Exhausted 352,288 input/lie cases on both endpoint and exact first hit through n=10, all interior h. Physical query distinctness tested in independent answer coordinates, hence preserved in the actual basis.

```js
const pc=x=>{let s=0;while(x){x&=x-1;s++}return s};
let cases=0,peak=0;
for(let n=3;n<=10;n++)for(let w=2;w<n;w++)for(let exact of [false,true]){
 const N=1<<n,last=1<<(n-1),prefix=last-1;
 const decode=y=>exact?((y^(y>>1))&prefix)^(y&last)^((y>>1)&(last>>1)):y;
 // y prefix is suffix-parity coefficients; x_i=y_i+y_{i+1}, with no cross into last.
 const f=y=>{let x=decode(y);return exact?pc(x)===w&&!!(x&last):pc(x)>=w};
 for(let y=0;y<N;y++)for(let lie=0;lie<=n+2;lie++){
  let used=new Set(),t=0;function ask(q){if(used.has(q))throw Error("duplicate");used.add(q);return (pc(q&y)&1)^Number(++t===lie)}
  let z=0;for(let i=0;i<n;i++)z|=ask(1<<i)<<i;
  let S=0;for(let i=0;i<n;i++)if(f(z^(1<<i))!==f(z))S|=1<<i;
  if(S===N-1)throw Error("fully sensitive");
  let out=f(z);
  if(S){
   let spare=[];for(let i=0;i<n;i++)if(!(S>>i&1))spare.push(1<<i);
   let q=pc(S)===1?S|spare[0]:S,r=pc(S)===1?S|spare[1]:S|spare[0];
   if(ask(q)!==(pc(q&z)&1))if(ask(r)!==(pc(r&z)&1))out=!out;
  }
  if(out!==f(y))throw Error(JSON.stringify({n,w,exact,y,lie}));
  cases++;peak=Math.max(peak,t);
 }
}
console.log({cases,peak});
```

Three independently located old themes:
* [March unique bad vertex basis](https://github.com/eliottcassidy2000/math/commit/4df5d6f598c5d3c4c660762f66fe1fde8099614b) found full rank from individual deletion defects, not merely aggregate counts. Here the entire sensitive set in a chosen basis controls the final repair mask.
* [March regular-tournament distance-three code](https://github.com/eliottcassidy2000/math/commit/8a6f26b46423a282bf12dc01ab5af49844444840) separates a restricted 24-word code from the full arc cube. The new fixed-bank bound explicitly requires every cross-label difference; the adaptive basis guard exploits only the sensitive neighbors of the observed word.
* [October Redei path-plus-chord parity calculus](https://github.com/eliottcassidy2000/math/commit/ec8927a9d7841ef460b89ecbb6f087a6fd7585db) studies which spanning path modifications preserve parity across all tournaments. Here a spanning prefix path is a literal basis of opposite-color exchange directions, ensuring at least one harmless flip at every valid first-hit state.

The next arithmetic task is to replace the full basis with a shorter prime-compatible partial observation and prove its one-error neighboring cosets cannot straddle the relevant cooling labels.
