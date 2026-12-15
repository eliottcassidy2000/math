# Chord covers characterize physical one-batch series-class repair

The [series-class result](https://github.com/eliottcassidy2000/math/commit/c78c32edb016fa79bc4e4805bccc2a8f3eea0e74) identifies an unresolved bad syndrome with one faulty edge on a quotient cycle of t edges; the lie has already been spent. A physical answer after the first panel is equivalent, up to a known bit, to whether the faulty edge lies in the cyclic interval between two queried quotient vertices. Available chords are the actual pairs of ports realized by legal physical cells; erase any pair without a fresh realization if rereads are forbidden. Multiple cells mapping to the same chord give the same information in this branch.

## Exact test at any budget

Draw the selected chords on the quotient circle. Two chords are neighbors if they strictly cross or share an endpoint. The bank distinguishes all t fault positions **iff**
1. its endpoints cover every quotient vertex, and
2. its graph of crossing-or-touching chords is connected.

To see this, walk the t possible fault positions around the quotient. Each bit toggles exactly at the endpoints of its chord. Two fault positions have the same signature iff the intervening nonempty proper consecutive block of quotient vertices contains either both or neither endpoint of every chord. An uncovered vertex is itself such a block. If a closed consecutive block exists despite endpoint coverage, any chord inside and any outside are disjoint and do not cross; the chord graph disconnects. Conversely, choose a component of a disconnected chord graph. An exterior chord cannot share an endpoint, and its endpoints must lie in a single gap between this component's endpoints: otherwise its two open sides both contain component endpoints. Because it crosses no component chord, every component chord lies wholly on one side and the two sides cannot cross or touch, contradicting connectedness. All exterior chords with endpoints in a particular gap therefore stay in that gap. A nonempty such gap is a closed consecutive block. This proves the test. In particular it gives a quadratic-time certificate for any given physical bank, without tabulating fault signatures and without optimizing over other first panels.

## Minimum-size consequences and the odd splice

Coverage forces q≥ceil(t/2).

- For t even, equality requires a perfect matching of the quotient vertices. It works exactly when its strict chord-crossing graph is connected. In particular, two consecutive vertices matched to each other make the bank fail unless t=2.
- For t odd, equality requires one vertex v of degree two and all other vertices of degree one. Split v into two adjacent copies. Split its two chord ends in the **same order** as their remote endpoints appear after v around the circle. These two chords now cross. The odd bank works iff the split even perfect matching is crossing-connected.

For the odd assertion, complement both bits if necessary so that just before v the two touched coordinates are 00. Just after v they are 11. Along the remaining original circle each of those coordinates toggles just once, in remote-end order, so precisely one of 01 and 10 cannot appear on that remaining arc. The stated split inserts exactly that missing two-bit state. All old signatures are unchanged and the new one cannot collide. The split may be a combinatorial certificate, not a physical operation or an extra query; the actual bank stays on the original t vertices.

Thus exact host attainability reduces to finding one of these port patterns using only physically realized chords. For the [no-reread Gray tripod](https://github.com/eliottcassidy2000/math/commit/e41de358e4ac5b5d66ee14ca2c8d4f062507c08c), the two deleted Gray comparisons provide the two chords meeting at the repeated reference port in the quotient. The two arms supply the matched depth chords. In contrast a host whose degree-one port can meet only an immediate neighbor demands an extra query endpoint nearby; the forced consecutive pair would fail the even equality test. More generally, if b rigid ports have disjoint three-port neighborhoods and each permits only its two cyclic neighbors, then each neighborhood needs one endpoint beyond the coverage count. If its middle port has just one endpoint, its chosen neighbor needs a second endpoint, since otherwise that pair is closed. Therefore q≥ceil((t+b)/2). This is a host test, not a claim that every theta panel has the same allowed chords.

## Unrestricted finite census and replay

The even census counts connected chord matchings on labeled cyclic positions. The odd census counts those on t+1 cyclic positions in which the particular adjacent split positions support crossing chords, times t choices of where the repeated port was. Counts for t=2,…,12 are 1,3,1,15,4,126,27,1395,248,18678,2830. These are quotient chord-bank counts, not counts of physical lifts of the ports. The criterion was independently checked against actual signatures on all 33,866 simple chord banks for t=2,…,6.

```js
const optimal = n=>{
 const t=n+(n%2), odd=n%2;
 function solve(C,chosen){
  if(!C.length){
   const m=chosen.length,seen=new Set([0]),stack=[0];
   const cross=([a,b],[c,d])=>(a<c&&c<b&&b<d)||(c<a&&a<d&&d<b);
   while(stack.length){const i=stack.pop();for(let j=0;j<m;j++)if(!seen.has(j)&&cross(chosen[i],chosen[j])){seen.add(j);stack.push(j);}}
   if(seen.size!==m)return 0;
   if(odd&&!cross(chosen.find(x=>x.includes(0)),chosen.find(x=>x.includes(1))))return 0;
   return 1;
  }
  let ans=0;for(let i=1;i<C.length;i++)ans+=solve(C.slice(1,i).concat(C.slice(i+1)),chosen.concat([[C[0],C[i]]]));
  return ans;
 }
 return solve(Array.from({length:t},(_,i)=>i),[])*(odd?n:1);
};
for(let t=2;t<=12;t++)console.log(t,optimal(t));
```

Archive transfers: [affine seam autocorrelation](https://github.com/eliottcassidy2000/abstract-structures/commit/7b2d1ff8119b9a29b45689568ff37c0e149ae663) tracks missing boundary contacts; [Petersen native pair bank](https://github.com/eliottcassidy2000/math/commit/ebc25383379bfdab8d65e9614efe1626a468ee65) keeps legal host pairs rather than substituting an abstract alphabet; [Pollock quaternion lift](https://github.com/eliottcassidy2000/math/commit/eac019874a50548230d48e972b38d1b8f610c33c) is a separate example of retaining an orientation mark through a geometric refinement. This decision criterion verifies one specified spent-lie branch of the parity comparison experiment; it is not a source of actual mismatches or integer heights.
