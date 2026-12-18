# A nine-return prefix can be repaired at exactly one named block

No nine-return survivor contains an eight-return window passing the restored bank. For the **prefix**, the best possible gap is nevertheless just **one physical choice block**. Exactly **33,035,266,368** nine-return survivors have a repairable prefix. Every such repair must change **block 5 of return 6** (global choice block 30, one-based). Every other single block is insufficient for every prefix.

This edit is in the five-block factorization of one return; the replacement has the same physical duration and total advance, so all subsequent offsets retain their reference. The long tape is tested before the edit and the short prefix after it. The modified tape is not claimed to still pass the long bank.

## Exact projection test

Take the [nine- and eight-return decision diagrams](https://github.com/eliottcassidy2000/math/blob/fc7080692a8f47bafe45e46b289d91ea48d3204e/research/gilbreath-hub-reopened-depths-no-window-heredity.md), with the short diagram embedded as a prefix. To test repair at coordinate j, existentially forget that coordinate in the short accepted language, without changing any other coordinate. In a reduced diagram, whenever a node at level j is reached, replace it by the OR of its children. If a branch already skipped j, it is unchanged. Intersect with the original long language and count. The calculation tests every possible setting of the replacement without enumerating full tapes. Since the original prefix count is zero, existentially forgetting one coordinate never counts a no-op repair.

## Replay

Use the constructor and prefix graft from the linked note. Store A, idx, node on the diagram object as there, and write B and R for the long diagram and the already-grafted short root. Then execute:

```js
const seen=new Map();
function or(a,b){B.clear();return B.apply(a,b,false);}
function forget(i,j){
 if(i<2||B.idx[i]>j)return i;
 const k=i+":"+j;if(seen.has(k))return seen.get(k);
 const z=B.idx[i]===j?B.A[i].reduce(or,0):B.node(B.idx[i],B.A[i].map(v=>forget(v,j)));
 seen.set(k,z);return z;
}
const candidates=[];
for(let j=0;j<40;j++){
 const r=forget(R,j);B.clear();
 const n=B.count(B.apply(B.state,r,true));
 if(n)candidates.push([j+1,String(n)]);
}
if(JSON.stringify(candidates)!=='[[30,"33035266368"]]')throw Error('prefix repair');
```

The move is an exact comparison between two depth-specific wheel languages. It does not construct consecutive primes or affect the leading Gilbreath boundary.
