# One wrong response on the late 248-gap satellite costs five raw interval reads

[Lagrange’s prime fixture and replay](https://github.com/eliottcassidy2000/math/blob/fa65f16d1df4bf136031961664005eec48dce165/research/gilbreath_248_satellite_collar_exact_two_depth_read.md) reduce the joint cap-four verdict at depths 174 and 175 to three marks, at offsets 95,98,108 from the 248-gap anchor, each valued 0 or 4. Let a,b,c be the corresponding heights divided by four, not toggles relative to the actual row. The report is the pair (abc,c), where products are ordinary products of bits. Fixed contributions to a raw interval sum can be subtracted. The six possible nonconstant raw readings are a,b,c,a+b,b+c,a+b+c.

With at most one arbitrary wrong answer, the exact worst-case costs on this eight-completion model are:

| read allowed | adaptive reads |
|---|---:|
| raw contiguous sum | 5 |
| arbitrary subset sum | 5 |
| arbitrary linear XOR | 6 |
| one named coordinate | 7 |

Five raw reads suffice even without adapting: read c once, a+b twice, and a+b+c twice. If two reports differ and c agrees, both sums differ, so at least four answers differ. If c differs, at least one of the two sums differs, so at least three answers differ. Their distance-three separation corrects one wrong answer; it does not require recovering a and b separately. In physical coordinates the repeated sums use [95,98] and [95,108] after subtracting each interval's known fixed contributions. Six fixed XOR reads also suffice by encoding the three bits using the six nonzero forms left after puncturing one column from the seven-form simplex code (distance at least three).

## All fixed distances

With repeats allowed, the exact fixed price for distance D between distinct reports is ceil(3D/2), even if arbitrary subset sums are allowed. For the lower bound take (a,b,c) equal to (1,1,1), (0,1,1), (1,1,0). The three reports are distinct, but every subset count takes at most two values on the three inputs: singleton counts are binary, two-site counts are 1 or 2, and the full counts are 2 or 3. Thus each read separates at most two of the three pairs. For the upper bound use c, a+b, and a+b+c with multiplicities floor(D/2), ceil(D/2), ceil(D/2). Every pair of distinct reports is separated by at least two of these types, so the distance is at least D. In particular a single erasure costs exactly three reads even adaptively: erasing the first leaves the original problem, whose clean cost is two.

## Finite optimality check

Maintain disjoint masks z,o for inputs compatible with respectively zero and one wrong reply. The only nonterminal states have different reports among the surviving inputs. For each allowed query, responses need only include every valid answer and one class for all other answers. If M is the mask of inputs where the response is correct, the successor is (z intersect M, (o intersect M) union (z minus M)). The test below checks all queries and possible replies by induction on remaining depth. The unrestricted subset search includes noncontiguous a+c; even that cannot reach four. An arbitrary out-of-range raw reply induces M=0. The table concerns synthetic height completions under the supplied cap model, not alternate primes, fault protection of the baseline, or arbitrary continuations.

```js
const Q=[1,2,3,4,5,6,7], a=(x,q)=>((x&q)&1)+((x&q)>>1&1)+((x&q)>>2&1);
const f=x=>x===7?2:x&4?1:0;
function solve(queries, answer, e, D, target=f){
 const Lev=queries.map(q=>{const m=new Map(); for(let x=0;x<8;x++){const v=answer(x,q);m.set(v,(m.get(v)||0)|(1<<x));}return [...m.values(),0]});
 const memo=new Map();
 function win(z,o,d){
  const cand=z|o, labels=new Set();for(let x=0;x<8;x++)if(cand>>x&1)labels.add(target(x));
  if(labels.size<=1)return true;if(!d)return false;
  const key=z+256*o+65536*d;if(memo.has(key))return memo.get(key);
  const w=Lev.some(L=>L.every(b=>win(z&b,(o&b)|(e?(z&~b):0),d-1)));
  memo.set(key,w);return w;
 }
 return win(255,0,D);
}
const min=(qs,answer)=>Array.from({length:8},(_,d)=>solve(qs,answer,1,d)).indexOf(true);
const results=[min(Q.filter(q=>q!==5),a),min(Q,a),min(Q,(x,q)=>a(x,q)%2),min([1,2,4],a)];
if(results.join()!=="5,5,6,7")throw Error(results);
```
