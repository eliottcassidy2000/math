# Chess openings: exact Nim obstructions and what the 39-line scan retains

Read the twenty starts as the legal first moves of standard chess, per the [FIDE starting position and move rules](https://handbook.fide.com/chapter/E012023). Use the exact 39-channel four-family [board parity scan](https://github.com/eliottcassidy2000/math/blob/c2661ba60e67a568567e8fee859129e0b140f96a/05-knowledge/results/chess_transpose_39_right_triangle_20261205/README.md). The old [39-to-Nim theorem](https://github.com/eliottcassidy2000/math/blob/c2661ba60e67a568567e8fee859129e0b140f96a/05-knowledge/results/nim39_fraction_dynamics_20261210/CHESS-CLOCK-NIM.md) uses idempotent convolution moves with heaps (2,4,6); it does not identify chess with that game. Here we test literal legal continuations and the most natural mirror-fortress candidate.

## Neither the root nor any of its twenty children is literally Nim

A position of finite ordinary Nim has total outdegree equal to the sum of its heap sizes. Every child has strictly smaller outdegree. Moreover if every child has outdegree exactly one less, all positive heaps are singletons, and every grandchild has outdegree exactly two less.

The chess root has twenty legal moves, and after **each** one Black still has twenty legal replies. Thus the root fails immediately. At 17 of the 20 positions after White's first move, Black has a reply after which White can make at least twenty moves. Those 17 fail at the next degree comparison. One may take ...a6 except after a3, f3, h3; all those remaining three have exactly 19 White moves after each of Black's 20 replies. If any were Nim it would have to be twenty size-one heaps. But after ...a6 and White Nf3, Black has 19 legal continuations, not 18, at all three of those starts. This rules out exact rooted move-graph isomorphism and any quotient that must distinguish all legal options at the levels used. It does not exclude a many-to-one strategic quotient, normal-play analogies on a separate game, or a win/draw classification. As a replay control the legal leaf counts through depth four are 1,20,400,8902,197281.

## The obvious mutual-fortress candidate fails from every start

Rank reflection together with color swap respects movement and conservation of castling sides. It does not supply a strategy. After every initial White move, Black can play its reflected move once. If Black then insists on reflection forever, White can force a failure by White's fourth move in every case. The listed move pairs are legal. In particular a reflected capture may try to move a piece that White has just captured, even if there is no check. At a check witness, the reflected move ignores check.

| White's start | Continuation, beginning with Black | Illegal reflected response | Reason |
|---|---|---|---|
| b1a3 | b8a6 a3b5 a6b4 b5c7 | b4c2 | ignores check |
| b1c3 | b8c6 c3b5 c6b4 b5c7 | b4c2 | ignores check |
| g1f3 | g8f6 b1a3 b8a6 a3b5 a6b4 b5c7 | b4c2 | ignores check |
| g1h3 | g8h6 b1a3 b8a6 a3b5 a6b4 b5c7 | b4c2 | ignores check |
| a2a3 | a7a6 b1c3 b8c6 c3b5 c6b4 b5c7 | b4c2 | ignores check |
| a2a4 | a7a5 a1a3 a8a6 a3b3 a6b6 b3b5 | b6b4 | reflects a captured piece |
| b2b3 | b7b6 b1a3 b8a6 a3b5 a6b4 b5c7 | b4c2 | ignores check |
| b2b4 | b7b5 b1a3 b8a6 a3b5 a6b4 b5c7 | b4c2 | ignores check |
| c2c3 | c7c6 d1b3 d8b6 b3b5 | b6b4 | reflects a captured piece |
| c2c4 | c7c5 d1b3 d8b6 b3b5 | b6b4 | reflects a captured piece |
| d2d3 | d7d6 c2c4 c7c5 d1a4 | d8a5 | ignores check |
| d2d4 | d7d5 d1d3 d8d6 d3b5 | d6b4 | ignores check |
| e2e3 | e7e6 d1f3 d8f6 f3f5 | f6f4 | reflects a captured piece |
| e2e4 | e7e5 d1f3 d8f6 f3f5 | f6f4 | reflects a captured piece |
| f2f3 | f7f6 b1a3 b8a6 a3b5 a6b4 b5c7 | b4c2 | ignores check |
| f2f4 | f7f5 e2e3 e7e6 d1h5 | d8h4 | ignores check |
| g2g3 | g7g6 f1h3 f8h6 h3d7 | h6d2 | ignores check |
| g2g4 | g7g5 b1a3 b8a6 a3b5 a6b4 b5c7 | b4c2 | ignores check |
| h2h3 | h7h6 b1a3 b8a6 a3b5 a6b4 b5c7 | b4c2 | ignores check |
| h2h4 | h7h5 b1a3 b8a6 a3b5 a6b4 b5c7 | b4c2 | ignores check |

None of these witnesses depends on castling, promotion, or en passant. The [actual fortress criterion](https://github.com/eliottcassidy2000/math/blob/c2661ba60e67a568567e8fee859129e0b140f96a/01-canon/theorems/THM-4613-chess-fortress-certificates-as-greatest-fixed-points-and-the-optionality-asymmetry.md) is a greatest-fixed-point safety condition: at one's own turns exhibit a safe move and at the opponent's turns check every legal move. To certify mutual nonloss use both certificates including the rule state required by the draw rules. The failures above refute this particular copycat policy, not all possible defensive regions. They do not solve the value of standard chess.

## What is retained by the 8×8 board scan

The initial occupancy changes are the edges of a forest on 26 occupied-or-target cells: two seven-vertex trees (one per knight flank) and four three-vertex pawn stars. Their 20 binary incidence vectors are therefore independent before the scan. The full four-family scan also has rank **20** on them; the successive scan ranks on this subspace are 3,6,14,20. Hence any labels on the 20 independent move vectors can be linearly programmed in the scan space. Exactly **five arbitrary XOR reads** suffice and are necessary for a single move. [Lagrange's seven-line bank](https://github.com/eliottcassidy2000/math/blob/ad462600b6384642ad458e1472f69ee51bcbf600/research/chess-opening-20-line-parity-seven-scan-bank.md) is optimal if readings must be individual physical lines.

If readings must instead be individual *square* flips there is another sharp cost, **15**. For distinct move edges, a square selection can leave at most one edge completely unobserved, and a selected vertex cannot have two unselected neighbors (they give identical singleton reports). These conditions are sufficient too: two selected endpoints give a unique pair report. Exhaust the two types of component, of orders seven and three. At either seven-vertex component the minimum is four squares, whether zero or one edge is left unobserved. At a three-vertex star it is two with zero unobserved and one with one unobserved. Total 2·4+4·2−1=15. For a witness use a3,c3,a2,c2 and f3,h3,f2,h2 on the two flanks, just b3 on its star, and d2,d3,e2,e3,g2,g3 on the other three stars.

The next layer is genuinely new. Take the forty formal occupancy changes, the twenty White changes and their twenty reflected Black changes. They are independent on the board (the two families occupy disjoint ranks), but their scanned span has dimension **29**. Its eleven-dimensional binary kernel, in the named forty move coordinates, has minimum weight **8**, attained by nine words. For example, one is the eight changes
```
b1a3 g1h3 a2a3 h2h3 b8a6 g8h6 a7a6 h7h6
```
whose total scan vanishes. Thus the scan distinguishes all XOR combinations of at most three formal move flags and all **400 legal two-ply positions**, even though it need not distinguish formal selections of four flags. By splitting the displayed relation into two groups of two White and two Black flags one gets an explicit alias of that size. This is a statement about jointly labeled moves, not about position values or a later legal history.

The older [39 weighted duad flag](https://github.com/eliottcassidy2000/math/blob/c2661ba60e67a568567e8fee859129e0b140f96a/05-knowledge/results/fifteen_flag_39_and_joint_marks_20261204/README.md), the [matrix–tiling interface](https://github.com/eliottcassidy2000/math/blob/c2661ba60e67a568567e8fee859129e0b140f96a/05-knowledge/results/matrix_tiling_trijection_five_states_20261205/README.md), and the [Rule 90 autonomous-quotient obstruction](https://github.com/eliottcassidy2000/math/blob/c2661ba60e67a568567e8fee859129e0b140f96a/05-knowledge/results/nim39_fraction_dynamics_20261210/CHESS-CLOCK-NIM.md) emphasize three genuinely different structures: a weighted prefix flag, a two-sheet encoding of sites, and a rule preserving moves. Equal dimensions or injective initial labels supply none of the missing safety or strategic data.

## Exact replay

```js
const names="abcdefgh",sq=(a,b)=>8*b+a,show=i=>names[i&7]+((i>>3)+1),lab=m=>m.map(show).join("");
const base=("RNBQKBNR"+"PPPPPPPP"+".".repeat(32)+"pppppppp"+"rnbqkbnr").split("");
const king=[[-1,-1],[-1,0],[-1,1],[0,-1],[0,1],[1,-1],[1,0],[1,1]];
const knight=[[-2,-1],[-2,1],[-1,-2],[-1,2],[1,-2],[1,2],[2,-1],[2,1]];
const same=(t,W)=>t!="."&&(t===t.toUpperCase())===W;
const inside=(x,y)=>x>=0&&x<8&&y>=0&&y<8, ap=(b,m)=>{let z=b.slice();z[m[1]]=z[m[0]];z[m[0]]=".";return z;};
function pseudo(B,W,attack=false){
 const m=[];
 for(let i=0;i<64;i++)if(same(B[i],W)){
  const t=B[i].toUpperCase(),x=i&7,y=i>>3;
  const s=W?1:-1;
  if(t==="P"){for(let d of [-1,1])if(inside(x+d,y+s)){
    const j=sq(x+d,y+s);if(attack||(B[j]!=="."&&!same(B[j],W)))m.push([i,j]);
   }
   if(!attack&&inside(x,y+s)&&B[sq(x,y+s)]==="."){m.push([i,sq(x,y+s)]);
     if(y===(W?1:6)&&B[sq(x,y+2*s)]===".")m.push([i,sq(x,y+2*s)]);
   }continue;
  }
  const J=t==="N"?knight:t==="K"||t==="Q"?king:t==="R"?king.filter(([a,b])=>a*b===0):king.filter(([a,b])=>a*b!==0);
  for(const [a,b] of J)for(let d=1;d<=(t==="K"||t==="N"?1:7);d++){
   const j=sq(x+a*d,y+b*d);if(!inside(x+a*d,y+b*d))break;
   if(!same(B[j],W))m.push([i,j]);if(B[j]!==".")break;
  }
 }
 return m;
}
function legal(B,W){return pseudo(B,W).filter(m=>{let z=ap(B,m),k=z.indexOf(W?"K":"k");return !pseudo(z,!W,true).some(([,j])=>j===k);});}
const ref=m=>m.map(i=>i^56);
const first=legal(base,true);
const C=first.map(m=>{const y=ap(base,m),opts=legal(y,false),counts=opts.map(j=>[lab(j),legal(ap(y,j),true).length]);const mirror=counts.find(([l])=>l===lab(ref(m)));return [lab(m),opts.length,mirror,counts.find(([l])=>l==="a7a6"),Math.min(...counts.map(x=>x[1])),Math.max(...counts.map(x=>x[1]))];});
const lines=Array.from({length:46},(_,i)=>({name:i<8?"rank"+(i+1):i<16?"file"+names[i-8]:i<31?"sum"+(i-16):"diff"+(i-38),cells:[]}));
for(let i=0;i<64;i++){let x=i&7,y=i>>3;for(const j of [y,8+x,16+x+y,38+y-x])lines[j].cells.push(i);}
const masks=lines.map(({name,cells})=>[name,first.reduce((s,m,i)=>s|((cells.includes(m[0])^cells.includes(m[1]))<<i),0)]);
const ranks=[];function rank(a){let p=[],r=0;for(let x of a)while(x){let i=31-Math.clz32(x);if(!p[i]){p[i]=x;r++;break;}x^=p[i];}return r;}
for(let m of [8,16,31,46])ranks.push(rank(masks.slice(0,m).map(x=>x[1])));

const W=[[["b1a3","b8a6","a3b5","a6b4","b5c7"],"b4c2",true],[["b1c3","b8c6","c3b5","c6b4","b5c7"],"b4c2",true],[["g1f3","g8f6","b1a3","b8a6","a3b5","a6b4","b5c7"],"b4c2",true],[["g1h3","g8h6","b1a3","b8a6","a3b5","a6b4","b5c7"],"b4c2",true],[["a2a3","a7a6","b1c3","b8c6","c3b5","c6b4","b5c7"],"b4c2",true],[["a2a4","a7a5","a1a3","a8a6","a3b3","a6b6","b3b5"],"b6b4",false],[["b2b3","b7b6","b1a3","b8a6","a3b5","a6b4","b5c7"],"b4c2",true],[["b2b4","b7b5","b1a3","b8a6","a3b5","a6b4","b5c7"],"b4c2",true],[["c2c3","c7c6","d1b3","d8b6","b3b5"],"b6b4",false],[["c2c4","c7c5","d1b3","d8b6","b3b5"],"b6b4",false],[["d2d3","d7d6","c2c4","c7c5","d1a4"],"d8a5",true],[["d2d4","d7d5","d1d3","d8d6","d3b5"],"d6b4",true],[["e2e3","e7e6","d1f3","d8f6","f3f5"],"f6f4",false],[["e2e4","e7e5","d1f3","d8f6","f3f5"],"f6f4",false],[["f2f3","f7f6","b1a3","b8a6","a3b5","a6b4","b5c7"],"b4c2",true],[["f2f4","f7f5","e2e3","e7e6","d1h5"],"d8h4",true],[["g2g3","g7g6","f1h3","f8h6","h3d7"],"h6d2",true],[["g2g4","g7g5","b1a3","b8a6","a3b5","a6b4","b5c7"],"b4c2",true],[["h2h3","h7h6","b1a3","b8a6","a3b5","a6b4","b5c7"],"b4c2",true],[["h2h4","h7h5","b1a3","b8a6","a3b5","a6b4","b5c7"],"b4c2",true]];
for(const [word,fail,check] of W) {
  let B=base,W=true;
  for(const z of word) {
    const m=legal(B,W).find(m=>lab(m)===z);
    if(!m)throw Error("illegal witness prefix: "+z);
    B=ap(B,m);W=!W;
  }
  if(legal(B,W).some(m=>lab(m)===fail))throw Error("the reflection is legal");
  if(pseudo(B,true,true).some(m=>B[m[1]]==="k")!==check)throw Error("wrong reason");
}
if(C.some(a=>a[1]!==20)||C.filter(a=>a[5]<20).map(a=>a[0]).join()!=="a2a3,f2f3,h2h3")
 throw Error("reply profile");
for(const a of ["a2a3","f2f3","h2h3"]) {
  let B=base,W=true;
  for(const z of [a,"a7a6","g1f3"]){
    B=ap(B,legal(B,W).find(m=>lab(m)===z));W=!W;
  }
  if(legal(B,false).length!==19)throw Error("singleton Nim check");
}
const frame=m=>lines.reduce((s,{cells},j)=>s|BigInt(cells.includes(m[0])^cells.includes(m[1]))<<BigInt(j),0n);
const both=first.concat(first.map(ref)).map(frame);
const P=[],K=[];
for(let i=0;i<both.length;i++){
  let x=both[i],m=1n<<BigInt(i);
  while(x){
    let j=x.toString(2).length-1;
    if(!P[j]){P[j]=[x,m];break;}
    x^=P[j][0];m^=P[j][1];
  }
  if(!x)K.push(m);
}
let min=40,atMin=0;
for(let i=1;i<1<<K.length;i++){
  let x=0n;for(let j=0;j<K.length;j++)if(i>>j&1)x^=K[j];
  let w=0;for(;x;x&=x-1n)w++;
  if(w<min){min=w;atMin=0}if(w===min)atMin++;
}
if(String(ranks)!=="3,6,14,20"||K.length!==11||min!==8||atMin!==9)throw Error("scan checksum");
```
