# Six distinct adaptive pooled reads on the four-toggle Pascal plateau

On the [twelve-input Pascal rise clock](https://github.com/eliottcassidy2000/math/blob/1bdb970b9cbaf85efab0e28b739fdbb504a5e925/research/gilbreath-pascal-rise-clock-sharp-parity-witnesses.md), certify the reference with toggles at positions 2, 3, 4, 12 against every word of toggle weight at most three, with one silently wrong answer. With arbitrary pooled XORs, six adaptive reports are sharp even if a query cannot be repeated. If pools are required to use only the four named toggle coordinates, seven are sharp without rereads. Thus one extra toggle coordinate is both necessary and sufficient to save the seventh read under this distinct-query rule. The fifth coordinate is not assumed trusted.

Lagrange's [independent distinct-pool construction](https://github.com/eliottcassidy2000/math/blob/b8af61ef0304ff18cbfd0e1163a4c8aea72190c5/research/lagrange-gilbreath-pascal-adaptive-pooled-noise.md) uses five outside coordinates and a fixed first bank. Here only one outside coordinate is used; the branch can change before all five first-bank checks.

The [fixed budget is seven](https://github.com/eliottcassidy2000/math/blob/e395ef865d52e259d1bd02d2e850ee55f1cf5663/research/heraclitus-gilbreath-pascal-pooled-noise-exact-griesmer.md), and the [adaptive budget with rereads is six](https://github.com/eliottcassidy2000/math/blob/7b98f0154f5054bf4a8cc68606a7307f50390a1a/research/hadamard-gilbreath-pascal-pooled-adaptive-exact-griesmer.md). Distinct refers to complete query masks along each realized path, not disjoint underlying input sets. Invertibility of the finite Pascal transform preserves distinctness when converting toggle masks to raw parity pools.

## Distinct bank

XOR each reply with its known reference answer. Write the four named displacement bits in the low four bits of x, and any single outside toggle (for instance position 1) in bit 4. The reference is x=0. In a bad word the low nibble is nonzero. If it has weight one, the outside bit must be zero: three original toggles already survive. If the low nibble has weight at least two, allow either value outside. There are 26 bad projections. This is a support-weight constraint, not an extra measurement of the outside bit.

Read masks 1,2,4,8,15 until the first nonzero report. If there is none, accept. If it is at step j, switch to the listed continuation, rejecting immediately at the next nonzero and accepting only if the continuation is all zero.

| j | Continuation masks |
|---:|:---|
| 1 | 2,3,4,5,8 |
| 2 | 3,4,6,8 |
| 3 | 5,6,8 |
| 4 | 9,10 |
| 5 | 31 |

For the last branch, the four initial zero reports mean a bad word compatible with the history has exactly one named displacement (it uses its lie on that singleton); the total parity report 1 is correct. Such a displacement cannot also turn on the outside bit, so 31, a physically different pool, repeats the needed answer on this branch only. The other branches can be checked by the small replay below. All accepting transcripts have at most one 1, so none can reject the reference. The replay checks all 27 projections with each of the six possible lie positions or no lie.

## Lower bounds and replay

For six as a lower bound, restrict to the 15 nonempty deletions of the reference toggles. On a putative five-question strategy, pad the all-zero path to length five if necessary. The resulting linear map on four bits must have minimum nonzero weight at least two, since otherwise a bad deletion can mimic the all-zero transcript with one lie. Its image is a dimension-four hyperplane in five bits that contains no unit vector; hence it is the even-weight code. It has a word with 1 in the last coordinate and precisely one earlier 1. The transcript with its only 1 at the last query is then consistent with the reference and that deletion, each with one lie. The queries along that transcript are the same as the zero path's. This proves impossibility even with rereads or outside pools.

For the four-coordinate, distinct-mask case, a state is (A,B,U), where A and B are bitsets of messages compatible with zero or one lie and U is the used-mask bitset. A branch only needs to separate message 0 from all others. If M is the set answering 1, the 0 child is (A\M,(B\M)∪(A∩M),U∪{q}) and the 1 child interchanges M and its complement. This is exhaustive. The depth-six search is false (5,616 cached nonterminal states with the order below); seven distinct masks suffice by the fixed result above.

```js
const tail = [[2,3,4,5,8],[3,4,6,8],[5,6,8],[9,10],[31]];
const parity = x => x ? 1 ^ parity(x & (x-1)) : 0;
let checks = 0;
for (let x=0; x<32; ++x) {
  const w=x&15;
  if (x && (!w || (x>=16 && !(w&(w-1))))) continue;
  for (let f=0; f<=6; ++f) {
    let k=0, s=new Set(), reject=false;
    const ask=q=>{
      if (s.has(q)) throw Error("repeated mask");
      s.add(q);
      return parity(q&x) ^ (++k===f);
    };
    for (const [j,q] of [1,2,4,8,15].entries()) {
      if (ask(q)) { reject=tail[j].some(ask); break; }
    }
    if (reject!==!!x || k>6) throw Error([x,f]);
    ++checks;
  }
}
if (checks!==189) throw Error(checks);

const masks=Array.from({length:16},(_,q)=> {
  let m=0;
  for(let x=0;x<16;x++) m|=parity(q&x)<<x;
  return m;
});
const memo=new Map();
function wins(A,B,U,r) {
  const S=A|B;
  if (!(S&1)||S===1) return true;
  if (!r) return false;
  const k=[A,B,U,r].join();
  if(memo.has(k)) return memo.get(k);
  for(let q=1;q<16;q++) {
    const bit=1<<q, M=masks[q], V=U|bit;
    if(U&bit) continue;
    if(wins(A&~M,(B&~M)|(A&M),V,r-1) &&
       wins(A&M,(B&M)|(A&~M),V,r-1)) {
      memo.set(k,true);
      return true;
    }
  }
  memo.set(k,false);
  return false;
}
if(wins(65535,0,0,6)||memo.size!==5616) throw Error(memo.size);
```

This certifies the given four-toggle parity diagnostic against the entire stated rival class. It does not certify a general prime-gap seed or the infinite Gilbreath conjecture.
