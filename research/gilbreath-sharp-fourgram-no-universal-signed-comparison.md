# No single fixed signed comparison decides first failure at sharp four-gram width

Use the exact width-13 wheel model of the [four-gram result](https://github.com/eliottcassidy2000/math/blob/9571c5c540814d028e2030307e8c0887d5bd149b/research/gilbreath-fourgram-sharp-all-prime-admissible-width-thirteen.md). The input includes both four-letter ends and the directed four-gram multiset of a positive half-gap tape. A read at row t and position i returns the sign of the two neighboring entries before absolute subtraction. Give the tester the full three-way sign, including ties. **There is no single fixed address (t,i) that decides first-failure depth on all admissible records**, even with that stronger read and even restricting to the common-wheel model.

For any pair with identical starting information and different first failures, a successful fixed address belongs to its difference mask of three-way signs. The four certificates below have empty intersection of those masks. Each pair is admissible on one common wheel, checked independently at every relevant prime. Their failure pairs are 7/6, 8/6, 7/5, and 6/4. In particular a device that samples a fixed signed comparison must be allowed a second read somewhere. This shows neither that two fixed reads suffice nor that a record-dependent one-read policy fails. It does not assert any of the tapes are realized by consecutive primes.

## Replay

```js
const cert=[[[1,2,4,8,6,6,6,70,8,6,6,70,3],[1,2,4,8,6,6,70,8,6,6,6,70,3],7,6],[[1,2,4,8,10,8,10,8,19,8,10,8,4],[1,2,4,8,10,8,19,8,10,8,10,8,4],8,6],[[1,2,4,8,10,8,10,23,4,8,10,23,1],[1,2,4,8,10,23,4,8,10,8,10,23,1],7,5],[[1,2,4,8,16,2,4,8,61,2,4,8,1],[1,2,4,8,61,2,4,8,16,2,4,8,1],6,4]];
const record = a => JSON.stringify([a.slice(0,4), a.slice(-4),
  a.slice(3).map((_,i)=>a.slice(i,i+4).join(",")).sort()]);
function geometry(a) {
  const v=a.slice(), s=[]; let first=a.length;
  for(let t=0;v.length;t++){
    if(first===a.length && v[0]!==1) first=t;
    for(let i=0;i+1<v.length;i++){
      const u=v[i+1]-v[i]; s.push(Math.sign(u));v[i]=Math.abs(u);
    }
    v.pop();
  }
  return [first,s];
}
const offsets = a=>a.reduce((r,x)=>(r.push(r.at(-1)+2*x),r),[0]);
let candidates=Array.from({length:78},(_,i)=>i);
for(const [a,b,ea,eb] of cert){
  if(a.length!==13||b.length!==13||record(a)!==record(b)) throw Error("record");
  const [da,sa]=geometry(a), [db,sb]=geometry(b);
  if(da!==ea||db!==eb||da===db)throw Error("first hit");
  const O=[...new Set([...offsets(a),...offsets(b)])];
  const P=[2,3,5,7,11,13,17,19,23];
  if(O.length>=29||P.some(p=>new Set(O.map(x=>x%p)).size===p))throw Error("wheel");
  candidates=candidates.filter(i=>sa[i]!==sb[i]);
}
if(candidates.length)throw Error("one fixed sign survives");
```

The witnesses come from matching four-gram positions by index, deciding the last shared safe prefix via the exact fold inverse, and then varying the remaining free letters. Bounds used to find the witnesses are not assumptions in the proof.

Archive pulls: [Rule 30 physical seam](https://github.com/eliottcassidy2000/math/commit/830a3e0a544bacc63ea0ad4ff0d84c9bc95952f7) for addressed cross-fold reads; [eight–nine square-sum octagons](https://github.com/eliottcassidy2000/math/commit/5c7c02f80604e60d0145f623c6cc757cc2cddd8a) for the distinction between a common clock and an individual orbit; [smoothing-cut selection](https://github.com/eliottcassidy2000/math/commit/6084f3b0f7c77b1e89286fcffa84c32f995aa89d) for why local witnesses need not admit a global uniform selection.

## Stronger shallow-read obstruction

The last pair in the certificate, the one with failures 6 versus 4, has **identical entire comparison-sign tapes in comparison rows 0 and 1**, including every tie. Indeed the first two rows have 12+11=23 comparison addresses and none are in that pair's difference mask. Thus even adaptive access to all comparisons in the first two rows cannot resolve first failure, including when the query depends on the record. This does not rule out a single deeper comparison chosen using that record. The same replay verifies it by checking `geometry(cert[3][0])[1].slice(0,23)` equals the corresponding slice for `cert[3][1]`.
