# Ten live histories with one clocked chess board and one current repetition count

This strengthens the [five-history result](https://github.com/eliottcassidy2000/math/blob/89c0a16ef8fb389521529402a340f61e3e55c4b1/research/chess-opening-repetition-five-history-states-same-full-board.md). For every one of the twenty first moves, there is a ply-16 state with ten different live histories, all with the same full position, rights, clocks and current repetition count (four). Every two are distinguished by a common legal continuation with an automatic fivefold draw in exactly one history. Thus any exact continuation model on these states requires at least **four further bits even after retaining the current repetition count**. This concerns exact continued play, not a forced or mutual fortress.

## A three-arm history register

Mirror White's first move on the same files with Black's pieces. Use the right knight if the first move touches files a–c, and the left knight otherwise. Each paired edge moves the chosen White knight, then mirrors on Black's side.

| Wing | Hub | Home arm | Second arm | Third arm | Detour sites for the three arms |
|---|---|---|---|---|---|
| Left | a3 | b1 | c4 | b5 | c3, a5, c3 |
| Right | h3 | g1 | f4 | g5 | f3, h5, f3 |

Enter the hub from home, then make exactly three round trips, taking arms in their listed order. For each weak composition `(a,b,c)` of 3 use those respective multiplicities. All ten histories finish in 16 plies at the same hub, on its fourth visit. The arm counts are `(1+a,b,c)`, where the extra one at home is the mirrored opening position. Paired intermediate positions also stay below five.

For two different histories, choose any arm where their counts differ. Move from the hub to that arm and shuttle to the listed detour and back until the higher-count history draws. The detour and its unpaired intermediate positions are fresh, and the suffix does not revisit the hub. The only exception to freshness of a directed approach is the first hub-to-arm edge if previously traversed, which then has at most four visits including this approach. Nothing else draws first, and the lower-count history remains live. Optional draws are not claimed. No en-passant or castling state changes occur during a suffix. This uses the [FIDE repetition rule](https://handbook.fide.com/chapter/E012023), articles 9.2.2 and 9.6.1.

The register is a fixed-weight three-coordinate slice, not an unordered elapsed-time count: `a+b+c=3` fixes the clock and the hub count, while choosing a future exit reads one named coordinate. This is the same marked-return distinction as [aliquot 20 / radix-nine first return](https://github.com/eliottcassidy2000/math/blob/dc30712f4286981152816a40045533bd0e7427b0/05-knowledge/results/aliquot_20_metagraph_10_radix9_64_first_return_20261209.md), not a mathematical identification with that ten-node metagraph.

## Replay

Run after the definitions through `const first=legal(base,true)` in the [opening audit](https://github.com/eliottcassidy2000/math/blob/41bef8a6f2425be9411f6af31979193173aec640/research/chess-opening-nim-obstruction-and-fortress-mirror-audit.md). Exact output: `{openings:20,histories:10,pairs:900}`.

```js

const read=s=>sq(names.indexOf(s[0]),Number(s[1])-1);
const configs=(opening)=> opening.some(i=>(i&7)<3)
? {hub:"h3",leaf:["g1","f4","g5"],fresh:["f3","h5","f3"]}
: {hub:"a3",leaf:["b1","c4","b5"],fresh:["c3","a5","c3"]};
function game(opening){
 const s={b:base,w:true,counts:new Map([[base.join("")+"W",1]]),done:false,ply:0};
 function play(m){
  if(s.done||!legal(s.b,s.w).some(a=>lab(a)===lab(m)))throw Error("bad move "+lab(m));
  s.b=ap(s.b,m);s.w=!s.w;s.ply++;
  const k=s.b.join("")+(s.w?"W":"B"),n=1+(s.counts.get(k)??0);
  s.counts.set(k,n);s.done=n===5;return n;
 }
 play(opening);play(ref(opening));
 s.step=(x,y)=>{const m=[read(x),read(y)];play(m);return play(ref(m));};
 s.key=()=>s.b.join("")+(s.w?"W":"B");
 return s;
}
const vectors=[];
for(let a=0;a<=3;a++)for(let b=0;b<=3-a;b++)vectors.push([a,b,3-a-b]);
let pairs=0;
for(const opening of first){
 const {hub,leaf,fresh}=configs(opening);
 function history(v){
  const s=game(opening);
  s.step(leaf[0],hub);
  for(let i=0;i<3;i++)for(let j=0;j<v[i];j++){s.step(hub,leaf[i]);s.step(leaf[i],hub);}
  if(s.done||s.ply!==16||s.counts.get(s.key())!==4)throw Error("bad endpoint");
  return s;
 }
 const k=history(vectors[0]).key();
 for(let x=0;x<vectors.length;x++)for(let y=x+1;y<vectors.length;y++){
  const a=vectors[x],b=vectors[y],i=a.findIndex((d,i)=>d!==b[i]);
  const lo=history(a[i]<b[i]?a:b),hi=history(a[i]<b[i]?b:a);
  if(lo.key()!==k||hi.key()!==k)throw Error("unequal endpoints");
  const t=4-Math.max(a[i],b[i])-(i===0?1:0);
  for(const s of [lo,hi]){
   s.step(hub,leaf[i]);
   for(let j=0;j<t;j++){s.step(leaf[i],fresh[i]);s.step(fresh[i],leaf[i]);}
  }
  if(lo.done||!hi.done)throw Error("not separated");
  pairs++;
 }
}
console.log({openings:first.length,histories:vectors.length,pairs});

```
