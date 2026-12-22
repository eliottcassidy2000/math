# Every optimal actual-prime width-two bank for five through eleven gaps

Combines [Fermat's singleton and fused-boundary witnesses at every intermediate length](https://github.com/eliottcassidy2000/math/blob/19ca2ef8946f2751912c5067fdec432aec9f4b00/research/fermat-gilbreath-all-fixed-fault-frontiers-five-through-eleven-gaps.md), [Cauchy's nine actual nonsingleton witnesses at L=11](https://github.com/eliottcassidy2000/math/blob/a6b8a8879ecdadd5f70b5e5002b99451b2345355/research/cauchy-gilbreath-sharp-width-all-defective-cuts-actual-prime-witnesses.md), and [the all-depth singleton-component classification](https://github.com/eliottcassidy2000/math/blob/feb66dbe98df471083c08b5ef25ea142469eda55/research/euclid-gilbreath-trusted-span-width-two-complete-optimal-bank-count.md).

The exact number of one-lie apex-only banks attaining both minimum count and width two, with free exact total span and ordered prime residues mod12, is now 3,2,8,2,13,2,18 at L=5,...,11 respectively. No unrestricted-tape assumption is needed in this range.

The defective degree-feasible bank classification says that a size-optimal width-two bank fails precisely when its cut-word path has at least two singleton components. Selecting those two components specifies an even derivative with ones at raw gap positions u,v (zero-based). Its height cut is the interval u<i≤v. All width-two degree-feasible banks at lengths six and seven already correct every cut. The unique defective pairs for lengths eight, nine, ten are respectively 2,4,4. Below are actual prime witnesses for *all ten*. This is a sufficiency/necessity count within the jointly sharp count-width menu, not every prime-only interval bank of arbitrary width.

| L | u,v | two first primes | raw span | apices |
|---:|---|---|---:|---|
|8|3,7|48481 / 137353|60|6 / 0|
|8|0,4|128767 / 206923|106|7 / 1|
|9|4,8|234961 / 1855741|82|2 / 8|
|9|3,8|995329 / 2019001|70|1 / 5|
|9|0,5|476009 / 663581|80|0 / 2|
|9|0,4|289169 / 513977|84|5 / 1|
|10|3,9|786881 / 9412973|98|4 / 0|
|10|5,9|464749 / 2362729|70|4 / 2|
|10|0,4|230221 / 577849|90|2 / 0|
|10|0,6|2918477 / 5428637|90|0 / 2|

Each pair differs on precisely the interval cut determined by u,v. Both changes in the half-gaps are multiples of six, so all ordered residues mod12 and every binary difference row agree. Each pair preserves total span exactly. All 1,680 integer positions in these twenty windows were independently trial-divided. The following exact code contains the tapes and regenerates the defective pairs independently.

```js
const W=[
 {
  "L": 8,
  "u": 3,
  "v": 7,
  "starts": [
   48481,
   137353
  ],
  "t": [
   [
    3,
    2,
    3,
    13,
    2,
    3,
    3,
    1
   ],
   [
    3,
    2,
    3,
    7,
    2,
    3,
    3,
    7
   ]
  ],
  "aa": [
   6,
   0
  ],
  "span": 60
 },
 {
  "L": 8,
  "u": 0,
  "v": 4,
  "starts": [
   128767,
   206923
  ],
  "t": [
   [
    23,
    3,
    6,
    1,
    2,
    10,
    2,
    6
   ],
   [
    5,
    3,
    6,
    1,
    20,
    10,
    2,
    6
   ]
  ],
  "aa": [
   7,
   1
  ],
  "span": 106
 },
 {
  "L": 9,
  "u": 4,
  "v": 8,
  "starts": [
   234961,
   1855741
  ],
  "t": [
   [
    3,
    5,
    1,
    5,
    7,
    2,
    1,
    2,
    15
   ],
   [
    3,
    5,
    1,
    5,
    19,
    2,
    1,
    2,
    3
   ]
  ],
  "aa": [
   2,
   8
  ],
  "span": 82
 },
 {
  "L": 9,
  "u": 3,
  "v": 8,
  "starts": [
   995329,
   2019001
  ],
  "t": [
   [
    5,
    1,
    3,
    8,
    3,
    4,
    2,
    3,
    6
   ],
   [
    5,
    1,
    3,
    2,
    3,
    4,
    2,
    3,
    12
   ]
  ],
  "aa": [
   1,
   5
  ],
  "span": 70
 },
 {
  "L": 9,
  "u": 0,
  "v": 5,
  "starts": [
   476009,
   663581
  ],
  "t": [
   [
    7,
    2,
    1,
    5,
    1,
    9,
    11,
    3,
    1
   ],
   [
    1,
    2,
    1,
    5,
    1,
    15,
    11,
    3,
    1
   ]
  ],
  "aa": [
   0,
   2
  ],
  "span": 80
 },
 {
  "L": 9,
  "u": 0,
  "v": 4,
  "starts": [
   289169,
   513977
  ],
  "t": [
   [
    1,
    5,
    4,
    2,
    10,
    14,
    1,
    3,
    2
   ],
   [
    7,
    5,
    4,
    2,
    4,
    14,
    1,
    3,
    2
   ]
  ],
  "aa": [
   5,
   1
  ],
  "span": 84
 },
 {
  "L": 10,
  "u": 3,
  "v": 9,
  "starts": [
   786881,
   9412973
  ],
  "t": [
   [
    3,
    1,
    6,
    15,
    3,
    2,
    4,
    5,
    6,
    4
   ],
   [
    3,
    1,
    6,
    9,
    3,
    2,
    4,
    5,
    6,
    10
   ]
  ],
  "aa": [
   4,
   0
  ],
  "span": 98
 },
 {
  "L": 10,
  "u": 5,
  "v": 9,
  "starts": [
   464749,
   2362729
  ],
  "t": [
   [
    2,
    7,
    2,
    1,
    2,
    12,
    1,
    3,
    2,
    3
   ],
   [
    2,
    7,
    2,
    1,
    2,
    6,
    1,
    3,
    2,
    9
   ]
  ],
  "aa": [
   4,
   2
  ],
  "span": 70
 },
 {
  "L": 10,
  "u": 0,
  "v": 4,
  "starts": [
   230221,
   577849
  ],
  "t": [
   [
    3,
    3,
    3,
    9,
    8,
    4,
    5,
    6,
    3,
    1
   ],
   [
    9,
    3,
    3,
    9,
    2,
    4,
    5,
    6,
    3,
    1
   ]
  ],
  "aa": [
   2,
   0
  ],
  "span": 90
 },
 {
  "L": 10,
  "u": 0,
  "v": 6,
  "starts": [
   2918477,
   5428637
  ],
  "t": [
   [
    1,
    6,
    5,
    3,
    6,
    1,
    8,
    12,
    1,
    2
   ],
   [
    7,
    6,
    5,
    3,
    6,
    1,
    2,
    12,
    1,
    2
   ]
  ],
  "aa": [
   0,
   2
  ],
  "span": 90
 }
];
const prime=x=>{if(x<2||x%2===0)return x===2;for(let d=3;d*d<=x;d+=2)if(x%d===0)return false;return true};
const apex=g=>{while(g.length>1)g=g.slice(1).map((v,i)=>Math.abs(v-g[i]));return g[0]};
let count=0;
for(let w of W){
 let {L,u,v,starts,t,span,aa:ap}=w;
 let P=t.map((g,i)=>{let p=[starts[i]];for(let x of g)p.push(p.at(-1)+2*x);
  for(let x=p[0];x<=p.at(-1);x++){ count++;if(prime(x)!==p.includes(x))throw Error("prime");}
  if(p.at(-1)-p[0]!==span||apex(g)!==ap[i])throw Error("metadata");return p});
 if(P[0].some((x,i)=>x%12!==P[1][i]%12)||ap[0]===ap[1])throw Error("residue");
 for(let i=0;i<=L;i++)for(let j=i+1;j<=L;j++)
 if((P[0][j]-P[0][i]!==P[1][j]-P[1][i])!==((i>u&&i<=v)!==(j>u&&j<=v)))throw Error("cut");
}
if(count!==1680)throw Error("witness count");
for(let L=6;L<=10;L++){
 let E=[];for(let i=0;i<=L;i++)for(let j=i+1;j<=Math.min(i+2,L);j++)E.push([i,j%L,i,j]);
 let degree=new Uint8Array(L),left=new Uint8Array(L),good=0,bad=0,targets=new Set();
 for(let [a,b] of E){left[a]++;left[b]++}
 function visit(k,es){
  let goal=Math.ceil(3*L/2);
  if(es.length>goal||es.length+E.length-k<goal)return;
  for(let i=0;i<L;i++)if(degree[i]+left[i]<3||degree[i]>3+(L%2))return;
  if(k===E.length){
   let J=[0,...E.filter(x=>!es.includes(x)&&x[3]-x[2]===2).map(x=>x[2]+1).sort((a,b)=>a-b),L];
   let S=[];for(let i=1;i<J.length;i++)if(J[i]-J[i-1]===1)S.push(J[i]-1);
   if(S.length<=1){good++;return;}bad++;
   for(let i=0;i<S.length;i++)for(let j=i+1;j<S.length;j++)targets.add(S[i]+","+S[j]);
   return;
  }
  let [a,b]=E[k];left[a]--;left[b]--;degree[a]++;degree[b]++;es.push(E[k]);visit(k+1,es);
  es.pop();degree[a]--;degree[b]--;visit(k+1,es);left[a]++;left[b]++;
 }
 visit(0,[]);
 let supplied=new Set(W.filter(w=>w.L===L).map(w=>w.u+","+w.v));
 if(targets.size!==supplied.size||[...targets].some(s=>!supplied.has(s)))throw Error("target coverage");
 let expect=L%2?(5*L-19)/2:2;
 if(good!==expect)throw Error("count");
 console.log(L,good,bad,[...targets]);
}
```

Three archive transfers:
- [S152 marked-break symmetric cut restrictions](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/session152_sequences_20261103/cut_realizability/README.md) distinguishes merely degree-feasible carriers from physical tournament cuts; here the ten arithmetic witnesses close exactly the failure of degree alone.
- [S188 cyclic ambient contrast](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/session188_structural_bridges_20261104/cyclic_ambient_synthesis/PROOF.md) does not infer ambient distinction from local scalar change; our pairs compare the entire marked observation bank and actual consecutive-prime guard, not just a formal two-gap change.
- [S249 connected-interaction compiler](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/sequence_gf_20261110/SYNTHESIS.md) chooses connected component structure before counting. Here this makes the witness list sparse: nine pairs at L=11 rather than all 1023 quotient cuts, ten across L=8,9,10.

This result concerns finite interior arrays, not a general leading-wall theorem. Prime witnesses for the defective components at larger sizes are not established.
