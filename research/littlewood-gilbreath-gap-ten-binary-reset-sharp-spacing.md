# The depth-18 binary reset only needs gap tens fifteen apart

The [isolated-ten reset](https://github.com/eliottcassidy2000/math/blob/fa4e919dcb230e1dc67c1e48cd2855b543e891e2/research/gilbreath-isolated-gap-ten-binary-reset-at-depth-eighteen.md) allows one gap ten per nineteen positions. In fact **one per fifteen positions suffices**. Equivalently two gap tens must differ by at least 15 in gap index. Above prime 11, if ordinary gaps are at most ten and this spacing holds, row 18 of half-gap differences is binary and later rows are exactly XOR. Neither shortening the wait to depth 17 nor lowering the spacing to 14 is possible under Dickson's conjecture.

## Exact finite proof

A depth-18 apex uses 19 raw gaps. Thus the spacing-15 rule permits two gap tens in a cone, and their positions must be retained. The wheel modulo 2310 admits 130,974 cone/residue pairs with that spacing; 65,128 apices are zero and 65,846 are one. Every prime window starting above 11 is included in the wheel. The following replay generates each pair once; it streams the right edge of the difference triangle. Appending b to the top gives the new right-edge values v[0]=b and v[i]=|v[i-1]-u[i-1]|, where u is the previous right edge.

```js
const W=2310, L=19, ps=[2,3,5,7,11];
const unit=Array.from({length:W},(_,r)=>ps.every(p=>r%p!==0));
const edge=Array.from({length:L+1},()=>new Uint8Array(L));
function count(spacing) {
  const hist=[0,0,0,0,0];
  function visit(r,n,lastTen) {
    if(n===L) {hist[edge[n][n-1]]++;return;}
    for(let b=1;b<=5;b++) {
      if(b===5 && n-lastTen<spacing) continue;
      const w=(r+2*b)%W;
      if(!unit[w]) continue;
      const u=edge[n],v=edge[n+1];
      v[0]=b;
      for(let j=1;j<=n;j++) v[j]=Math.abs(v[j-1]-u[j-1]);
      visit(w,n+1,b===5 ? n : lastTen);
    }
  }
  for(let r=0;r<W;r++) if(unit[r]) visit(r,0,-100);
  return hist;
}
if(String(count(15))!=="65128,65846,0,0,0") throw Error("reset");
```

Once an entire row is binary, adjacent absolute difference is XOR on every later existing window. This is a local theorem: the interval need not be extendible, and there is no assertion about the prime-2 boundary.

## Boundary witnesses

At spacing 14, the word
`(5,1,2,1,2,4,3,2,3,3,4,3,2,4,5,4,3,3,2)`
has height 2 at depth 18. Its two tens are at zero-based indices 0 and 14. Start residue 841 works modulo 2310. The twenty marked prime offsets miss at least one residue modulo 13, 17 and 19; larger primes are automatic, so this is an admissible tuple. At depth 17 the one-ten word `(2,3,3,4,3,2,3,3,4,3,3,2,3,4,5,1,2,1)` similarly has height 2 and is admissible. The latter was already found in the one-ten binary-reset work. The spacing-14 witness is a distinct obstruction: an independent wheel filter cannot discard these two tens.

To get conditional consecutive-prime witnesses, attach a distinct prime larger than the span to each unmarked odd offset, requiring it to be divisible by that guard. These guards never hit any marked offset. Apply CRT and Dickson to the marked forms, as in [the height-three fence](https://github.com/eliottcassidy2000/math/blob/951bce5660171da76aa7940947d67dc6ba0af098/research/littlewood-gilbreath-one-gap-ten-thirteen-depth-fence.md). No such boundary witness is claimed as an unconditional prime block. The order and separation of the rare marks play the role analogous to the [marked Rule 180 short seams](https://github.com/eliottcassidy2000/abstract-structures/blob/27c9b6d4011e0fb61c3a44dbff95fdb338be8e90/abstract-concepts/rule180-short-seam-directional-length-marks.md); no random independence is transferred.
