# Sharp signed-magnitude chamber for the seven-cell cap-breaking cone

[Riemann's depth-155 replay](https://github.com/eliottcassidy2000/math/blob/4b23c38687b07ed4cbbc938228d3ccd7b4544b31/research/gilbreath_sparse_cap_six_materialization_and_first_breaking_cones.md) finds the divided seven-cell cone (4,0,10,1,10,0,0) at the first depth-161 cap-six failure. On his protected grid u,v in {8,10,12}, the apex of (4,0,u,1,v,0,0) is |u−v−4|. Here is the exact domain of that shortcut and a parity-preserving failure outside it.

Let a,c≥0 and u,v≥c. In the seed (a,0,u,c,v,0,0), put A=||u−a|−c|, B=v−c, W=||u−v|−c|. Its third fold is (A,W,W,B), and the fourth is (|A−W|,0,|B−W|). Thus the divided apex is exactly

    F = min(|A−B|, |A+B−2W|).

Indeed the difference of the endpoint distances is |A−B| if W lies outside or at either boundary of [min(A,B),max(A,B)], and otherwise is |A+B−2W|. No estimates or independence assumptions enter.

## Sharp entire-box threshold

For L≥a+2c and L>0, on [L,H]² the simpler |u−v−a| gives the exact apex everywhere **if and only if H≤2L−a**. For sufficiency, W≤max(c,H−L−c)≤L−a−c≤min(A,B). If H>2L−a then (u,v)=(L,H) has A<W<B and the simplified answer strictly overestimates. In particular, with a=4,c=1 and lower bound 8, upper bound 12 is sharp: the signed-difference formula cannot be carried over to all inputs in a larger even box.

## Minimal correction in the mixed region

For u≥a+c the exact read is the minimum of |d−a| and |s−a−2c−2||d|−c||, with d=u−v and s=u+v. For a cap C, any |d−a|≤C is certainly safe; otherwise the sum only needs a band-membership check centered at a+2c+2||d|−c| with radius C. No need to recover both raw heights exactly.

In the original chart, (6,12) and (8,14) both have d=−6 and the same parity labels at every seed slot, but yield divided apices 2 and 6. They straddle raw cap six. These are synthetic continuations of the local shape, not prime fixtures. The theorem complements [Schnirelmann's synthetic fixed-prime-residue edit](https://github.com/eliottcassidy2000/each-problem/blob/6a3e204b5cfac7d1d91e4880085ee4707dcc8995/gilbreath/depth-161-cap-frontier-shared-gap-and-parity-preserving-edit.md): a marked dominant gap, Pascal colors and even one signed comparison need not be a sufficient statistic if the order chamber was not certified. This does not change the actual finite cap frontier.

## Replay

```js
let checked=0, boxes=0;
const ab=Math.abs;
function fold(t) {
  while(t.length>1) t=t.slice(1).map((x,i)=>ab(x-t[i]));
  return t[0];
}
for(let a=0;a<=8;a++)for(let c=0;c<=5;c++)
for(let u=c;u<=24;u++)for(let v=c;v<=24;v++){
  const A=ab(ab(u-a)-c),B=v-c,W=ab(ab(u-v)-c);
  if(fold([a,0,u,c,v,0,0])!==Math.min(ab(A-B),ab(A+B-2*W)))throw Error([a,c,u,v]);
  checked++;
}
for(let a=0;a<=8;a++)for(let c=0;c<=5;c++)
for(let L=Math.max(1,a+2*c);L<=20;L++)for(let H=L;H<=25;H++){
  let ok=true;
  for(let u=L;u<=H&&ok;u++)for(let v=L;v<=H;v++)
    if(fold([a,0,u,c,v,0,0])!==ab(u-v-a)){ok=false;break;}
  if(ok!==(H<=2*L-a))throw Error([a,c,L,H]);
  boxes++;
}
console.log({checked,boxes,aliases:[[6,12],[8,14]].map(([u,v])=>fold([4,0,u,1,v,0,0]))});
```
