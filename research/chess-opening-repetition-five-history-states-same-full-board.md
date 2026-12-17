# Five different draw histories at one clocked board, after every chess opening

[Lagrange's en-passant alias](https://github.com/eliottcassidy2000/math/blob/30d999ad56a557622d44d59c280a23a48f8d4abf/research/chess-opening-board-scan-cannot-preserve-four-ply-moves.md) shows that diagrams can lose a legal move. This is a different loss, still present after adding the usual en-passant mark, castling rights, next mover and both move counters. **After each of the twenty openings there are five histories at one such recorded state, pairwise distinguishable by their future automatic draws.** Any exact continuation quotient on this family needs at least **three binary bits beyond the conventional recorded board state**. The witnesses are cooperative continuations, not a forced draw strategy.

Automatic fivefold draws use [FIDE Laws of Chess, articles 9.2.2 and 9.6.1](https://handbook.fide.com/chapter/E012023). Decline optional draw claims in the construction. Capture, pawn, and castling events do not occur in the quiet suffixes; no position has an en-passant option after the first two moves (White has no pawn on its fifth rank). Thus the board and mover are sufficient to check equal-position occurrences in these explicit histories, not to tell how many have already occurred.

## Uniform construction for all first moves

Take any first White move and its legal rank-reflected Black response. Let B be the resulting symmetric board (White next). Choose an untouched knight wing: if White's first move touches files a,b,c, use the right wing; otherwise use the left. A paired step is an ordinary White knight move and its rank-reflected Black reply. Use the following white squares, with the reflected black squares on the other shore.

| Wing | B: home | M: target | F: main detour | A: alternate | E: alternate detour | Q: fresh continuation |
|---|---|---|---|---|---|---|
| left | b1 | a3 | c4 | c3 | a4 | b5 |
| right | g1 | h3 | f4 | f3 | h4 | g5 |

The paired paths are B–M–F, B–A–E and M–Q. Each symbol denotes the full position at the end of the paired step, with both chosen knights at the corresponding squares. Every edge is a normal uncapturing knight move in each direction, and is legal in these fixtures. The other pieces are untouched.

For r=2,3,4,5 take (B A B) repeated 5−r times, then B→M, then (M F M) repeated r−1 times. For r=1 take B A E A B followed by two copies of (B A B), then B→M. Shared endpoints in a path are not counted twice. In every case there are nine paired steps after the first two plies, ending at the same M on ply 20. The two counters also agree because all eighteen added plies are quiet. Position M has occurred exactly r times. No other symmetric or unpaired intermediate position occurs five times in any case. The r=5 history first draws at its final position; the other four remain live.

For r<s, give both histories the same suffix consisting of 5−s copies of (M Q M). The Q route is fresh in every earlier history, including its unpaired intermediate states. The history with s visits now draws automatically, whereas the one with r does not. This distinguishes every pair of the five histories by a common sequence of actual legal moves (the empty suffix distinguishes history 5 from the others). The replay checks all twenty opening choices and all 200 comparisons.

An even earlier two-history version works from the initial board itself. Repeat B A B four times, versus B A E A B twice: both finish on the initial board after 16 quiet plies, but only the first is an automatic draw. No fivefold draw can occur before ply 16: between identical positions the side-to-move agrees and a two-ply cycle cannot restore each side's moved piece, with capture or promotion irreversible. Thus this two-history terminal alias occurs at the earliest possible fivefold horizon.

## Even the current position's repetition count is not enough

Make two histories with four visits to M: use the one B–A–B delay and then, after first arriving at M, do three excursions M–F–M in one history or three M–Q–M in the other. The current M count and both move counters now also agree. Continue M→F→Z→F, where Z is a5 on the left wing or h5 on the right, with the corresponding reflected Black squares. This is a normal quiet paired continuation; Z has not occurred previously. At its end F occurs for the fifth time in the first history, but just the second time in the other. No previous state has become a fivefold draw in either. Thus the additional history must concern positions other than the current one as well, even if the immediate terminal rule is computed from the current count.

This makes the boundary of the earlier [39-line opening audit](https://github.com/eliottcassidy2000/math/blob/41bef8a6f2425be9411f6af31979193173aec640/research/chess-opening-nim-obstruction-and-fortress-mirror-audit.md) explicit. A scan or even a complete current board can carry neither the terminal predicate nor these short distinguished futures. Likewise a fortress certificate that relies on automatic repetition must name the history that the defender can actually force; a collaboration-only loop is not such a certificate.

## Archive draws

- [Aliquot 20 / radix-nine marked first return](https://github.com/eliottcassidy2000/math/blob/dc30712f4286981152816a40045533bd0e7427b0/05-knowledge/results/aliquot_20_metagraph_10_radix9_64_first_return_20261209.md): different detours can preserve elapsed time while changing return counts. Here replacing two short detours by one long one prevents a premature draw at B.
- [Poset incidence response states](https://github.com/eliottcassidy2000/math/blob/dc30712f4286981152816a40045533bd0e7427b0/05-knowledge/results/session88_symmetry_certificates_20261028/archive/poset_future_state_theorem.md): a quotient must answer the same labeled continuation, not merely agree on its present observable. The fresh Q suffix serves exactly that role.
- [Four-marker reflection-erased decks](https://github.com/eliottcassidy2000/math/blob/dc30712f4286981152816a40045533bd0e7427b0/05-knowledge/results/riemann_four_marker_reflection_erased_depth_and_chirality_20261212.md): raw symmetry pooling can hide a persistent phase choice. In these chess fixtures the diagram has already forgotten something stronger, the visit count, even before pooling reflection or line sums.

## Replay

The code below appends to the simple orthodox move generator in the [opening audit](https://github.com/eliottcassidy2000/math/blob/41bef8a6f2425be9411f6af31979193173aec640/research/chess-opening-nim-obstruction-and-fortress-mirror-audit.md), from its definitions through `const first=legal(base,true)`. All tested continuations after the first paired moves are uncapturing knights, so there is no special move omission in that replay.

```js
const parse=s=>sq(names.indexOf(s[0]),+s[1]-1);
function stateAfterOpening(m){
 const other=ref(m);if(!legal(ap(base,m),false).some(b=>lab(b)===lab(other)))throw Error("opening mirror");
 const B=ap(ap(base,m),other),count=new Map([[base.join("")+"W",1],[ap(base,m).join("")+"B",1],[B.join("")+"W",1]]);
 return {B,W:true,count,draw:false,half:base[m[0]].toUpperCase()==="P"?0:2,ply:2};
}
function play(s,label,quiet=false){
 if(s.draw)throw Error("prior terminal");
 const m=legal(s.B,s.W).find(m=>lab(m)===label);
 if(!m)throw Error("illegal "+label);
 const pawn=s.B[m[0]].toUpperCase()==="P",cap=s.B[m[1]]!==".";
 if(quiet&&(s.B[m[0]].toUpperCase()!=="N"||cap))throw Error("not a knight shuffle");
 s.half=pawn||cap?0:s.half+1;s.B=ap(s.B,m);s.W=!s.W;s.ply++;
 const key=s.B.join("")+(s.W?"W":"B"), n=(s.count.get(key)??0)+1;s.count.set(key,n);s.draw=n===5;return n;
}
function paired(s,x,y){
 const a=parse(x),b=parse(y);
 play(s,lab([a,b]),true);return play(s,lab(ref([a,b])),true);
}
let boards=0, pairs=0;
for(const opening of first){
 const useRight=opening.some(i=>(i&7)<3);
 const [b,m,f,alt,end,fresh]=useRight?["g1","h3","f4","f3","h4","g5"]:["b1","a3","c4","c3","a4","b5"];
 const make=r=>{
  let s=stateAfterOpening(opening);
  for(let k=0;k<5-r;k++){
    paired(s,b,alt);
    paired(s,alt,b);
  }
  let ct=paired(s,b,m);
  for(let k=1;k<r;k++){paired(s,m,f);ct=paired(s,f,m);}
  return [s,ct];
 };
 const run=r=>{
  if(r>1)return make(r);
  let s=stateAfterOpening(opening);
  paired(s,b,alt);paired(s,alt,end);paired(s,end,alt);paired(s,alt,b);
  for(let k=0;k<2;k++){paired(s,b,alt);paired(s,alt,b);}
  let ct=paired(s,b,m);return [s,ct];
 };
 const outs=Array.from({length:5},(_,i)=>run(i+1));
 const key=s=>[s.B.join(""),s.W,s.half,s.ply].join("|");
 if(outs.some(([s,c],i)=>key(s)!==key(outs[0][0])||s.ply!==20||c!==i+1||s.draw!==(i===4)))throw Error(lab(opening)+" collision");
 for(let r=1;r<=5;r++)for(let v=r+1;v<=5;v++){
  const [[A],[B]]=[run(r),run(v)];
  for(let j=0;j<5-v;j++)for(const st of [A,B]){paired(st,m,fresh);paired(st,fresh,m);}
  if(A.draw||!B.draw)throw Error(lab(opening)+" distinguishing suffix");
  pairs++;
 }
 boards++;
}


for(const opening of first){
 const right=opening.some(i=>(i&7)<3);
 const [b,m,f,alt,q,z]=right?["g1","h3","f4","f3","g5","h5"]:["b1","a3","c4","c3","b5","a5"];
 const H=[f,q].map(site=>{
   const s=stateAfterOpening(opening);
   paired(s,b,alt); paired(s,alt,b); paired(s,b,m);
   let ct=0;
   for(let a=0;a<3;a++){paired(s,m,site);ct=paired(s,site,m);}
   if(ct!==4||s.draw||s.ply!==20)throw Error("current count");
   return s;
 });
 if(H[0].B.join()!==H[1].B.join()||H[0].half!==H[1].half)throw Error("matched counters");
 for(const s of H){paired(s,m,f);paired(s,f,z);paired(s,z,f);}
 if(!H[0].draw||H[1].draw)throw Error("remote count");
}
console.log({boards,pairs});
```
