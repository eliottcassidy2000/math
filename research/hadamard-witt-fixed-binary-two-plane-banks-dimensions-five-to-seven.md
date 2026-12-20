# Fixed binary two-plane banks in ambient dimensions five, six and seven

The dimension-four [two-plane test](https://github.com/eliottcassidy2000/absolute-shtuka/blob/17d6c21cb59bbb2ffbdbd06dddde30b840252fe0/research/euclid-witt-fixed-bank-gap-binary-two-plane.md) extends exactly: the smallest fixed banks in ambient dimensions 5,6,7 have **24,54,115** reads. The corresponding adaptive costs are 21,45,93 by the [unmarked adaptive formula](https://github.com/eliottcassidy2000/absolute-shtuka/blob/3bc590f44bfd3bc56e4cd7293ed9af4eeacdc031/research/euclid-witt-height-unmarked-codimension-exact-budget.md).

An unread set U of nonzero points must have distinct unordered pair sums and at most one zero-sum triple. Indeed intersecting two-planes differ by a zero-sum quadruple; disjoint two-planes differ by two disjoint zero-sum triples. In a set with distinct pair sums, two different zero-sum triples cannot intersect. Conversely a zero-sum quadruple is the symmetric difference of the planes obtained by completing either pairing to triples at their shared pair sum. This is exactly the obstruction to distinguishing the two planes.

In dimension 5, eight unread points would have to span the ambient space (dimension 4 allows at most five). Make five of them the standard basis. Any extra point has Hamming weight 2,4 or 5 (weight 3 would give a forbidden zero-sum quadruple); there is at most one of each weight, since two weight-four points differ in exactly two basis bits. To reach eight points all three types must occur. But the weight-four and weight-five points give a second zero-sum triple using their difference, a basis vector. Hence seven is maximal, witnessed by 1,2,4,8,16,3,29 in binary integer notation. Direct enumeration without basis normalization gives 208,320 such optimal banks.

For 6 and 7, any improvement over the smaller-dimension maximum has full span. Normalize one basis to the standard one and run this exact replay (BigInt stores the pair-sum set). The maximum sizes are 9 and 12, respectively.
```js
for (const d of [5,6,7]) {
  const base = Array.from({length:d}, (_,i)=>1<<i);
  const bit = x => 1n<<BigInt(x);
  let sums=0n, counts=Array(2*d+1).fill(0), best=base;
  for (let i=0;i<d;i++) for(let j=i+1;j<d;j++) sums|=bit(base[i]^base[j]);
  function visit(a, used, triples, start) {
    counts[a.length]++;
    if (a.length>best.length) best=a.slice();
    for(let x=start;x<1<<d;x++) {
      if((x&(x-1))===0) continue;
      let fresh=0n, ok=true;
      for(const y of a) {
        const b=bit(x^y);
        if(used&b) {ok=false;break;}
        fresh|=b;
      }
      const next=triples+Number((used>>BigInt(x))&1n);
      if(ok&&next<=1) visit([...a,x],used|fresh,next,x+1);
    }
  }
  visit(base,sums,0,1);
  console.log(d,best,counts.filter(Boolean));
}
```
The nonzero depth counts by dimension are (1,15,42), (1,37,381,735), and (1,85,2688,34965,148155,104160). An iteration only adds a point when all its new pair sums were absent, and the only new zero-sum triple would use an already present pair sum equal to the added point. Thus the replay is exhaustive after normalization. This prices local fixed query banks, not arithmetic descent.
