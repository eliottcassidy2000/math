# The tetrahedral four-omission height table is realized by absolute differences

[Riemann's quadratic taxonomy](https://github.com/eliottcassidy2000/math/blob/784397521727816a155ab3db314f3b4a2330e001/research/riemann-gilbreath-four-omission-quadratic-table-classification.md) left open an integer lift of its tetrahedral parity signature. Three explicit lifts are below. The starting tape is the actual list of odd primes from 3 through the indicated anchor. The appended points are synthetic.

| Anchor | Appended points | Optional points |
|---|---|---|
| 11 | 13, 17, 21, 31, 37, 45, 55 | 13, 17, 37, 45 |
| 71 | 81, 85, 93, 101, 109 | 81, 85, 93, 101 |
| 433 | 439, 451, 479, 511, 539 | 439, 451, 479, 511 |

In every row, at the common terminal point the integer height, not just its parity, is
`1 - sum_i x_i + sum_{i<j} x_i*x_j`, where `x_i=1` means omit that point. By omission weight 0,1,2,3,4 the heights are 1,0,0,1,3. No earlier appended exit exceeds 1, in any mask. Thus all six tetrahedral edges really occur in the quadratic height polynomial, yet the overflow predicate is exactly four-way AND. This gives a height-three quadratic example alongside the height-two matching found earlier. The 433 row passes the 3–5 wheel on all five appended points, but still skips primes and uses composites. None is a counterexample to Gilbreath.

For four consecutive optional sites immediately after an actual prime prefix, with all five raw half-gaps at most 6, an exact census through anchor 71 gives no witness before 71. At 71 there are four with cap 5 and sixteen with cap 6, including the four; none has cap 4. The gapped witness at 11 is not in the contiguous census.

## Replay

```js

const cases = [
 [11,[1,2,2,5,3,4,5],[0,1,4,5]],
 [71,[5,2,4,4,4],[0,1,2,3]],
 [433,[3,6,14,16,14],[0,1,2,3]]
];
function prime(n){for(let d=2;d*d<=n;d++)if(n%d===0)return false;return n>=2;}
function bottom(points){
 let r=points.slice(1).map((x,i)=>(x-points[i])/2);
 while(r.length>1)r=r.slice(1).map((x,i)=>Math.abs(x-r[i]));
 return r[0];
}
let count=0;
for(const [p,g,O] of cases){
 let prefix=[];for(let x=3;x<=p;x+=2)if(prime(x))prefix.push(x);
 let x=p;const suffix=g.map(d=>x+=2*d);
 if(p===433&&!suffix.every(t=>t%3&&t%5))throw Error("wheel");
 let h=[];
 for(let m=0;m<16;m++){
  const s=suffix.filter((_,j)=>!(O.includes(j)&&(m>>O.indexOf(j)&1)));
  const trail=s.map((_,j)=>bottom(prefix.concat(s.slice(0,j+1))));
  const w=m.toString(2).replace(/0/g,"").length;
  if(trail.at(-1)!==1-w+w*(w-1)/2||trail.slice(0,-1).some(t=>t>1))throw Error("height");
  h.push(trail.at(-1));count++;
 }
 console.log(p,suffix,h);
}
if(count!==48)throw Error("mask count");

```

To reproduce the cap census, for each prime anchor from 5 through 71 and each cap in `[4,5,6]`, replace the prescribed half-gaps with all `cap**5` positive vectors bounded by the cap, let `O=[0,1,2,3]` and keep precisely those passing all sixteen replay checks. For a faster exact replay compute each prefix's right edge once and use the update `[x,|x-e[0]|,||x-e[0]|-e[1]|,...]`; checking the full mask first is a rejection shortcut, not a weaker predicate.
