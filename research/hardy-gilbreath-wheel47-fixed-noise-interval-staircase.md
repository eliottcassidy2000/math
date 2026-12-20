# The fixed-noise interval staircase is sharper than the clean read staircase

Use the same first 262,144 half-gaps starting at 3, standard bands and parity, and full 47-wheel as the [complete local-choice computation](https://github.com/eliottcassidy2000/math/blob/be221769285ec7f445a5470a6841f49720cf63b9/research/heraclitus-gilbreath-wheel47-exact-binary-deadline-distribution.md). We certify the actual integer row. There is no endpoint or exact raw gap input. The interval bank is fixed and each interval can be used only once.

| Row | One announced erasure | One wrong answer (or two erasures) |
|---|---:|---:|
| 80 | 24 | 36 |
| 81–82 | 22 | 33 |
| 83 | 21 | 32 |
| 84 | 19 | 29 |
| 85 | 18 | 27 |
| 86–87 | 17 | 26 |
| 88 | 14 | 21 |
| 89 | 13 | 20 |
| 90–91 | 11 | 17 |
| 92–93 | 10 | 15 |
| 94–95 | 9 | 14 |
| 96 | 7 | 11 |
| 97–109 | 5 | 8 |
| 110–113 | 4 | 6 |
| 114–115 | 3 | 5 |
| 116–117 | 2 | 4 |
| 118–127 | 2 | 3 |
| 128 | 0 | 0 |

At row 110 the original seed thus costs four fixed distinct interval bits against one erasure and six against one lie, versus three in [Shannon's clean staircase](https://github.com/eliottcassidy2000/math/blob/d806153a5c1293a0df1ccdf021fc4d270447ef93/research/shannon-gilbreath-wheel47-sharp-interval-deadline-staircase-80-128.md). Row 81 drops from 24 to 22 with one erasure even though the clean budget stays 14. This extends [Hadamard's row-80 cut-packing law](https://github.com/eliottcassidy2000/math/blob/7f078d3213ff4dd48ccf6ddcd28f44a08fc9b94e/research/hadamard-gilbreath-row80-fixed-interval-mixed-fault-circulants.md) down to the last surviving switches.

## Why the bounds are sharp

At each plateau there are n explicitly legal bad tapes at its last row with disjoint nonempty displaced-cut supports. An exact subtotal can differ from the reference on at most two of these tapes. With D required transcript disagreements, at least ceil(nD/2) intervals are necessary, even for full integer sums. For rows 116–117 the two supports have sizes one and two, so at most two distinct intervals can distinguish both; at distance three a fourth interval is required. At rows 118–127 there is one singleton witness and D intervals are necessary.

At the first row of each plateau we have n cut marks of both signs (if n≥2), each allowing only zero or its stated sign. Every bad local choice moves some mark, and the local groups have disjoint moved-cut ownership, so combined choices cannot cancel the marks. Thus a bad tape gives a nonconstant coloring modulo 3 of the cut marks. Any edge with unequal colors is a disagreeing interval. For n≥3, querying the n-cycle gives D=2. For n≥4, a 3-edge-connected simple graph of ceil(3n/2) edges gives D=3: on even n take the cycle plus antipodal matching. A proper shore with only two crossings of the cycle is a consecutive interval; its smaller side has an antipodal edge out. For odd n contract one cycle edge in this construction on n+1; there is no triangle and therefore no duplicate edge, and contraction retains the cut bound.

For rows 114–115 set N=149679, P=149686, Q=149687, S=224659. The triangle N,P,S handles one erasure. Add N–Q and Q–S for a lie. For rows 116–117 use S–P and S–Q for an erasure, adding 0–P and 0–S for a lie. The late replay projects all 110,284 choices onto the named vertices: when the primary late positive packet is required, P and Q both move; N/S are nonpositive and P/Q nonnegative. At rows 118–127 use D of S–0, S–1, S–2; cuts 0,1,2 are forced by the bands. The replay below checks all late projected combinations, including options that do not change the target row.

For a related adaptive result with **rereads**: at every row with n≥2, one lie and e announced erasures cost exactly n+1+e attempts. Use the distance-two bank, retry erasures, and reread the sole mismatch if exactly one is reported (the original degree-two idea was [Hadamard's row-80 argument](https://github.com/eliottcassidy2000/math/blob/a9fed25511f6571bbef84e288a847be2bbc3cd76/research/hadamard-gilbreath-row80-adaptive-one-lie-cycle-reread.md)). The lower bound erases the first e attempts. Along n−1 truthful answers some witness has disagreed at most once; on the last question, choose the reference answer if it agrees, or use that witness's answer if disagreeing is needed to keep it alive. Both tapes remain consistent with at most one lie. The sole-witness plateau instead needs 3+e, by the same two-tape argument. This does not claim a distinct adaptive result.

## Exact finite certificate

Each line records [first row, last row, signed upper cut list, disjoint lower witnesses]. A witness record is its archived independent group number followed by raw edit positions. Run the complete pinned replay above with `if(lastLife>112)late.push` replaced by `if(lastLife>0)late.push` and stop after `const v=certify(...);`. Then use:

```js
const cert=[
[80,80,[[31554,-1],[99445,-1],[100985,-1],[104065,1],[104073,-1],[104077,1],[126171,1],[141332,-1],[149679,-1],[149687,1],[152542,-1],[157674,1],[161438,-1],[161445,1],[163628,1],[189715,-1],[202317,-1],[224659,-1],[225278,1],[225963,-1],[235564,-1],[235590,-1],[235563,1],[256419,-1]],[[751,31553,31554],[2423,99444,99445],[2456,100984,100985],[2532,104064,104065],[2532,104072,104073],[2532,104076,104077],[3079,126170,126171],[3449,141331,141332],[3667,149678,149679],[3667,149686,149687],[3740,152541,152542,152547,152548],[3868,157673,157674],[3972,161437,161438],[3972,161444,161445],[4029,163627,163628,163635,163636],[4652,189714,189715],[4946,202316,202317],[5491,224658,224659],[5502,225277,225278],[5516,225962,225963,225964,225966],[5732,235563,235564],[5732,235589,235590],[5732,235562,235563,235567,235568],[6239,256418,256419]]],
[81,82,[[31554,-1],[99445,-1],[100985,-1],[104065,1],[104073,-1],[104077,1],[126171,1],[141332,-1],[149679,-1],[149687,1],[152542,-1],[157674,1],[161438,-1],[161445,1],[189715,-1],[202317,-1],[224659,-1],[225278,1],[235564,-1],[235590,-1],[235563,1],[256419,-1]],[[751,31553,31554],[2423,99444,99445],[2456,100984,100985],[2532,104064,104065],[2532,104072,104073],[2532,104076,104077],[3079,126170,126171],[3449,141331,141332],[3667,149678,149679],[3667,149686,149687],[3740,152541,152542,152547,152548],[3868,157673,157674],[3972,161437,161438],[3972,161444,161445],[4652,189714,189715],[4946,202316,202317],[5491,224658,224659],[5502,225277,225278],[5732,235563,235564],[5732,235589,235590],[5732,235562,235563,235567,235568],[6239,256418,256419]]],
[83,83,[[31554,-1],[99445,-1],[100985,-1],[104065,1],[104073,-1],[104077,1],[141332,-1],[149679,-1],[149687,1],[152542,-1],[157674,1],[161438,-1],[161445,1],[189715,-1],[202317,-1],[224659,-1],[225278,1],[235564,-1],[235590,-1],[235563,1],[256419,-1]],[[751,31553,31554],[2423,99444,99445],[2456,100984,100985],[2532,104064,104065],[2532,104072,104073],[2532,104076,104077],[3449,141331,141332],[3667,149678,149679],[3667,149686,149687],[3740,152541,152542,152547,152548],[3868,157673,157674],[3972,161437,161438],[3972,161444,161445],[4652,189714,189715],[4946,202316,202317],[5491,224658,224659],[5502,225277,225278],[5732,235563,235564],[5732,235589,235590],[5732,235562,235563,235567,235568],[6239,256418,256419]]],
[84,84,[[31554,-1],[99445,-1],[100985,-1],[104065,1],[104073,-1],[104077,1],[141332,-1],[149679,-1],[149687,1],[152542,-1],[157674,1],[161438,-1],[189715,-1],[202317,-1],[224659,-1],[225278,1],[235564,-1],[235563,1],[256419,-1]],[[751,31553,31554],[2423,99444,99445],[2456,100984,100985],[2532,104064,104065],[2532,104072,104073],[2532,104076,104077],[3449,141331,141332],[3667,149678,149679],[3667,149686,149687],[3740,152541,152542,152547,152548],[3868,157673,157674],[3972,161437,161438],[4652,189714,189715],[4946,202316,202317],[5491,224658,224659],[5502,225277,225278],[5732,235563,235564],[5732,235562,235563,235567,235568],[6239,256418,256419]]],
[85,85,[[31554,-1],[99445,-1],[100985,-1],[104065,1],[104073,-1],[104077,1],[141332,-1],[149679,-1],[149687,1],[152542,-1],[157674,1],[161438,-1],[189715,-1],[202317,-1],[224659,-1],[225278,1],[235564,-1],[256419,-1]],[[751,31553,31554],[2423,99444,99445],[2456,100984,100985],[2532,104064,104065],[2532,104072,104073],[2532,104076,104077],[3449,141331,141332],[3667,149678,149679],[3667,149686,149687],[3740,152541,152542,152547,152548],[3868,157673,157674],[3972,161437,161438],[4652,189714,189715],[4946,202316,202317],[5491,224658,224659],[5502,225277,225278,225279,225280],[5732,235563,235564],[6239,256418,256419]]],
[86,87,[[31554,-1],[99445,-1],[100985,-1],[104065,1],[104073,-1],[141332,-1],[149679,-1],[149687,1],[152542,-1],[157674,1],[161438,-1],[189715,-1],[202317,-1],[224659,-1],[225278,1],[235564,-1],[256419,-1]],[[751,31553,31554],[2423,99444,99445],[2456,100984,100985],[2532,104064,104065],[2532,104072,104073],[3449,141331,141332],[3667,149678,149679],[3667,149686,149687],[3740,152541,152542,152547,152548],[3868,157673,157674],[3972,161437,161438],[4652,189714,189715],[4946,202316,202317],[5491,224658,224659],[5502,225277,225278,225279,225280],[5732,235563,235564],[6239,256418,256419]]],
[88,88,[[31554,-1],[100985,-1],[104065,1],[104073,-1],[141332,-1],[149679,-1],[149687,1],[157674,1],[189715,-1],[202317,-1],[224659,-1],[225278,1],[235564,-1],[256419,-1]],[[751,31553,31554],[2456,100984,100985],[2532,104064,104065],[2532,104072,104073],[3449,141331,141332],[3667,149678,149679],[3667,149686,149687],[3868,157673,157674],[4652,189714,189715],[4946,202316,202317],[5491,224658,224659],[5502,225277,225278,225279,225280],[5732,235563,235564],[6239,256418,256419]]],
[89,89,[[31554,-1],[100985,-1],[104065,1],[104073,-1],[141332,-1],[149679,-1],[149687,1],[157674,1],[189715,-1],[202317,-1],[224659,-1],[235564,-1],[256419,-1]],[[751,31553,31554],[2456,100984,100985],[2532,104064,104065],[2532,104072,104073],[3449,141331,141332],[3667,149678,149679],[3667,149686,149687],[3868,157673,157674],[4652,189714,189715],[4946,202316,202317],[5491,224658,224659],[5732,235563,235564],[6239,256418,256419]]],
[90,91,[[31554,-1],[104065,1],[104073,-1],[141332,-1],[149679,-1],[149687,1],[157674,1],[189715,-1],[202317,-1],[224659,-1],[235564,-1]],[[751,31553,31554],[2532,104064,104065],[2532,104072,104073],[3449,141331,141332],[3667,149678,149679],[3667,149686,149687],[3868,157673,157674],[4652,189714,189715],[4946,202316,202317],[5491,224658,224659],[5732,235563,235564]]],
[92,93,[[31554,-1],[104065,1],[104073,-1],[141332,-1],[149679,-1],[149687,1],[157674,1],[202317,-1],[224659,-1],[235564,-1]],[[751,31553,31554],[2532,104064,104065],[2532,104072,104073],[3449,141331,141332],[3667,149678,149679],[3667,149686,149687],[3868,157673,157674],[4946,202316,202317],[5491,224658,224659],[5732,235563,235564]]],
[94,95,[[31554,-1],[104065,1],[104073,-1],[149679,-1],[149687,1],[157674,1],[202317,-1],[224659,-1],[235564,-1]],[[751,31553,31554],[2532,104064,104065],[2532,104072,104073],[3667,149678,149679],[3667,149686,149687],[3868,157673,157674],[4946,202316,202317],[5491,224658,224659],[5732,235563,235564]]],
[96,96,[[31554,-1],[104065,1],[149679,-1],[149687,1],[157674,1],[202317,-1],[224659,-1]],[[751,31553,31554],[2532,104064,104065],[3667,149678,149679],[3667,149686,149687],[3868,157673,157674],[4946,202316,202317],[5491,224658,224659]]],
[97,109,[[104065,1],[149687,1],[149679,-1],[202317,-1],[224659,-1]],[[2532,104064,104065],[3667,149678,149680],[3667,149685,149687],[4946,202315,202317],[5491,224658,224659]]],
[110,113,[[149679,-1],[149686,1],[202316,-1],[224659,-1]],[[3667,149678,149680],[3667,149685,149687],[4946,202315,202317],[5491,224658,224659]]],
[114,115,[[149679,-1],[149686,1],[224659,-1]],[[3667,149678,149680],[3667,149685,149687],[5491,224658,224659]]],
[116,117,[[149686,1],[224659,-1]],[[3667,149685,149687],[5491,224658,224659]]],
[118,127,[[224659,-1]],[[5491,224658,224659]]],
[128,128,[],[]]
];
const tab=new Map(v.late.map(([g,t,E])=>[[g,...E].join(),[t,E]]));
function h(E,j){return E.reduce((s,i)=>s+(i<j?v.d[i]/2:0),0)}
for(const [a,b,M,W] of cert){
 const seen=new Set(),owner=new Map();
 if(M.length!==W.length)throw Error("size");
 for(const w of W){
  const [t,E]=tab.get(w.join());
  if(t<=b)throw Error("witness already cooled");
  for(let j=E[0]+1;j<=E.at(-1);j++)if(h(E,j)){
   if(seen.has(j))throw Error("overlapping witness");seen.add(j);
  }
 }
 for(const [g,t,E] of v.late){
  let hit=false;
  for(const [j,s] of M)if(h(E,j)){
   if(h(E,j)!==s||(owner.has(j)&&owner.get(j)!==g))throw Error("sign/owner");
   owner.set(j,g);hit=true;
  }
  if(t>a&&!hit)throw Error("unhit");
 }
}
const marks=[0,1,2,149679,149686,149687,224659];
for(const [T,Q,R] of [
 [114,[[3,4],[4,6],[6,3]],[[3,5],[5,6]]],
 [116,[[4,6],[5,6]],[[0,4],[0,6]]],
 [118,[[0,6],[1,6]],[[2,6]]]]){
 const G=new Map(), Z=marks.map(()=>0);
 for(const [g,t,E] of v.late){
  const x=marks.map(j=>h(E,j)),bad=t>T;
  if(!bad&&x.every(j=>j===0))continue;
  if(!G.has(g))G.set(g,new Map());
  G.get(g).set(JSON.stringify([x,bad]),[x,bad]);
 }
 let acc=[[Z,false]];
 for(const [g,S] of G)acc=acc.flatMap(([x,bad])=>[[Z,false],...S.values()].map(([y,b])=>[x.map((a,i)=>a+y[i]),bad||b]));
 const dist=(X,B)=>B.reduce((s,[i,j])=>s+ +((X[i]-X[j])%3!==0),0);
 for(const [X,b] of acc)if(b&&(dist(X,Q)<2||dist(X,[...Q,...R])<3))throw Error("late bank");
}
```

The row-80 cycle versus cubic graph is a literal degree-two versus degree-three transition in evidence, not a statement about Moore girth, and the point where the positive packet disappears is a finite deadline, not an asymptotic bound. The distinction that mattered was preserving both the physical support of an independently bad tape and the sign of a marked cut; the two objects are dual only upon verification.
