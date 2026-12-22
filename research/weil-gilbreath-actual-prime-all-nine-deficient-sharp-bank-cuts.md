# Actual-prime apex-only optimal-bank multiplicity: all nine missing cuts are realized

2026-12-22. Completes the distinction in [Cauchy's sharp-width census](https://github.com/eliottcassidy2000/math/blob/a6f1e9c4b872ef9d305c57f4ed9d06db55dd0e14/research/cauchy-gilbreath-actual-prime-free-span-sharp-bank.md) and [Euclid's full-height count](https://github.com/eliottcassidy2000/math/blob/feb66dbe98df471083c08b5ef25ea142469eda55/research/euclid-gilbreath-trusted-span-width-two-complete-optimal-bank-count.md). For actual eleven-gap consecutive-prime windows with ordered residues mod12 and exact span authenticated, the 18 optimal width-two 17-read banks are **exactly** the apex-only optima as well. With one lie plus one erasure, the 188 width-three 22-read banks are also exactly the apex-only optima. This excludes all remaining degree-feasible banks by literal opposite-apex prime pairs, not just by failure of full-height decoding.

## Method

Fuse endpoints, keep distinct physical edges. Fermat/Hardy provide actual singleton witnesses forcing degree ≥d for d=3 or4. Enumerate all minimal-size width-(d−1) banks satisfying these degrees. For d=3 the 35 degree-feasible banks split 18 passing and 17 failing, with the following distinct deficient cuts (bit i names interior site i, fused endpoint excluded):

    30,62,126,240,254,1920,1984,2016,2032.

At d=4 the 192 degree-feasible banks split 188 passing and 4 failing, with cuts 62,126,1984,2016. Each mask is an interval of interior sites. Altering only the two boundary half-gaps by opposite multiples of six shifts precisely this block's relative prefix heights; preserves both span and ordered residues mod12. Hash the other nine half-gaps, sum of the two boundary gaps, first modified gap modulo six, and first prime residue mod12. Search for a repeated signature with genuinely distinct boundary gaps and opposite apex. Sieve through 80 million yields all nine; hash is retrieval only, not verification.

## Literal witnesses

```js
const W=[
 {
  "m": 30,
  "sites": [
   1,
   2,
   3,
   4
  ],
  "starts": [
   4835833,
   27301969
  ],
  "tapes": [
   [
    3,
    2,
    3,
    1,
    8,
    12,
    1,
    5,
    7,
    2,
    1
   ],
   [
    9,
    2,
    3,
    1,
    2,
    12,
    1,
    5,
    7,
    2,
    1
   ]
  ],
  "apices": [
   2,
   4
  ]
 },
 {
  "m": 62,
  "sites": [
   1,
   2,
   3,
   4,
   5
  ],
  "starts": [
   9083747,
   20684207
  ],
  "tapes": [
   [
    12,
    4,
    2,
    4,
    5,
    1,
    2,
    3,
    4,
    14,
    4
   ],
   [
    6,
    4,
    2,
    4,
    5,
    7,
    2,
    3,
    4,
    14,
    4
   ]
  ],
  "apices": [
   0,
   2
  ]
 },
 {
  "m": 126,
  "sites": [
   1,
   2,
   3,
   4,
   5,
   6
  ],
  "starts": [
   9462457,
   15671749
  ],
  "tapes": [
   [
    8,
    7,
    12,
    3,
    2,
    9,
    16,
    3,
    5,
    6,
    1
   ],
   [
    2,
    7,
    12,
    3,
    2,
    9,
    22,
    3,
    5,
    6,
    1
   ]
  ],
  "apices": [
   0,
   2
  ]
 },
 {
  "m": 240,
  "sites": [
   4,
   5,
   6,
   7
  ],
  "starts": [
   24665161,
   45419761
  ],
  "tapes": [
   [
    11,
    3,
    1,
    3,
    6,
    9,
    6,
    20,
    9,
    6,
    6
   ],
   [
    11,
    3,
    1,
    15,
    6,
    9,
    6,
    8,
    9,
    6,
    6
   ]
  ],
  "apices": [
   1,
   3
  ]
 },
 {
  "m": 254,
  "sites": [
   1,
   2,
   3,
   4,
   5,
   6,
   7
  ],
  "starts": [
   1704893,
   42173333
  ],
  "tapes": [
   [
    13,
    5,
    1,
    6,
    5,
    4,
    5,
    4,
    6,
    5,
    4
   ],
   [
    7,
    5,
    1,
    6,
    5,
    4,
    5,
    10,
    6,
    5,
    4
   ]
  ],
  "apices": [
   0,
   2
  ]
 },
 {
  "m": 1920,
  "sites": [
   7,
   8,
   9,
   10
  ],
  "starts": [
   13714777,
   68365417
  ],
  "tapes": [
   [
    2,
    6,
    12,
    1,
    2,
    3,
    7,
    5,
    3,
    1,
    5
   ],
   [
    2,
    6,
    12,
    1,
    2,
    3,
    1,
    5,
    3,
    1,
    11
   ]
  ],
  "apices": [
   2,
   4
  ]
 },
 {
  "m": 1984,
  "sites": [
   6,
   7,
   8,
   9,
   10
  ],
  "starts": [
   622103,
   4906943
  ],
  "tapes": [
   [
    3,
    7,
    3,
    2,
    9,
    3,
    1,
    9,
    5,
    1,
    26
   ],
   [
    3,
    7,
    3,
    2,
    9,
    9,
    1,
    9,
    5,
    1,
    20
   ]
  ],
  "apices": [
   11,
   1
  ]
 },
 {
  "m": 2016,
  "sites": [
   5,
   6,
   7,
   8,
   9,
   10
  ],
  "starts": [
   21835043,
   45635699
  ],
  "tapes": [
   [
    9,
    1,
    12,
    5,
    6,
    1,
    3,
    11,
    4,
    3,
    15
   ],
   [
    9,
    1,
    12,
    5,
    18,
    1,
    3,
    11,
    4,
    3,
    3
   ]
  ],
  "apices": [
   0,
   2
  ]
 },
 {
  "m": 2032,
  "sites": [
   4,
   5,
   6,
   7,
   8,
   9,
   10
  ],
  "starts": [
   8239069,
   11843233
  ],
  "tapes": [
   [
    5,
    7,
    2,
    10,
    11,
    6,
    3,
    1,
    6,
    3,
    8
   ],
   [
    5,
    7,
    2,
    4,
    11,
    6,
    3,
    1,
    6,
    3,
    14
   ]
  ],
  "apices": [
   3,
   1
  ]
 }
];
```

## Exact replay

```js
function prime(n){if(n<2)return false;for(let q=2;q*q<=n;q++)if(n%q===0)return false;return true}
function apex(t){while(t.length>1)t=t.slice(1).map((v,i)=>Math.abs(v-t[i]));return t[0]}
const masks=new Set(W.map(w=>w.m));
let ints=0,comparisons=0;
for(const w of W){
 const P=w.tapes.map((t,b)=>{const p=[w.starts[b]];for(let g of t)p.push(p.at(-1)+2*g);
 for(let x=p[0];x<=p.at(-1);x++){if(prime(x)!==p.includes(x))throw Error("adjacency");ints++}return p;});
 if(P[0].some((x,i)=>x%12!==P[1][i]%12)||w.tapes.some((t,b)=>apex(t)!==w.apices[b])||w.apices[0]===w.apices[1])throw Error("metadata");
 for(let i=0;i<=11;i++)for(let j=i+1;j<=11;j++){
  comparisons++;if((P[0][j]-P[0][i]!==P[1][j]-P[1][i])!==Boolean(((w.m>>(i%11))^(w.m>>(j%11)))&1))throw Error("cut");
 }
}
function census(d){
 const L=11,E=[];for(let i=0;i<=L;i++)for(let j=i+1;j<=Math.min(L,i+d-1);j++)E.push([i,j]);
 const target=Math.ceil(L*d/2),deg=Array(L).fill(0),rem=Array(L).fill(0),B=[];
 let local=0,global=0,excluded=0;const seen=new Set();
 for(const [u,v]of E){rem[u%L]++;rem[v%L]++}
 function dfs(i){
  if(B.length>target||B.length+E.length-i<target)return;
  for(let j=0;j<L;j++)if(deg[j]+rem[j]<d||deg[j]>d+(L*d%2))return;
  if(i===E.length){if(B.length!==target)return;local++;
   let bad=[]; for(let m=2;m<(1<<L);m+=2){
    let c=0;for(let [u,v]of B)c+=((m>>(u%L))^(m>>(v%L)))&1;
    if(c<d){bad.push(m);seen.add(m)}
   }
   if(!bad.length)global++;
   else{if(!bad.some(m=>masks.has(m)))throw Error("uncertified bank");excluded++}
   return;
  }
  let [u,v]=E[i],a=u%L,b=v%L;rem[a]--;rem[b]--;dfs(i+1);B.push(E[i]);deg[a]++;deg[b]++;dfs(i+1);B.pop();deg[a]--;deg[b]--;rem[a]++;rem[b]++;
 }
 dfs(0);return {local,global,excluded,seen:[...seen].sort((a,b)=>a-b)};
}
const a=census(3),b=census(4);
if(ints!==2250||comparisons!==594||a.local!==35||a.global!==18||a.excluded!==17||b.local!==192||b.global!==188||b.excluded!==4)throw Error("census");
```

Every deficient bank has a realized pair differing on fewer than d selected reads. For one lie (d=3), at most two differences can be divided between the two transcripts as one lie each. For one lie plus one erasure (d=4), erase one differing coordinate if there are three and divide the remaining at most two between the two lies. The received transcript, span and residues thus cannot distinguish the apices. Conversely the passing banks recover every height with the stated fault budget by standard minimum cut distance: two tapes with the same authenticated span have distinct prefix vectors modulo the fused constant, hence some nontrivial cut of equal potential differences, and all its edges disagree. Distance at least d is sufficient. All 2250 primality decisions and 594 physical interval comparisons passed, without trusting hash equality.

## Three cross-domain archive mechanisms

* [Rank-three frieze frame pairwise gluing frustration](https://github.com/eliottcassidy2000/math/blob/aab43a79831c692b12ae42d6f2693c56f8b7ef70/research/rank-three-frieze-frames-pairwise-gluing-frustration.md) demonstrates a gap which is invisible to every paired local test but visible to the common cut. Here singleton feasibility fails to guarantee global cut distance, and the new witnesses expose that failure in the actual arithmetic rather than in synthetic heights.
* [Trefoil winding square blocks and Pell inverse seam](https://github.com/eliottcassidy2000/math/blob/aab43a79831c692b12ae42d6f2693c56f8b7ef70/05-knowledge/results/trefoil_winding_square_blocks_planar_metric_pell_20261209.md) retains sum and difference and screens both branches against the original discrete seam. Here the matched sum of two boundary gaps defines a search fiber and the distinct branch must survive literal primality and apex tests.
* [Recamán two-erasure tournament rank threshold](https://github.com/eliottcassidy2000/math/blob/aab43a79831c692b12ae42d6f2693c56f8b7ef70/research/cauchy-recaman-two-erasure-exact-prime-threshold-all-layers.md) tests every named pair of edge coordinates, rather than trusting the rank count alone. Here the quotient graph's deficient cut must have a named physical prime realization before excluding an apex bank.

These are exact finite multiplicities at L=11 in the specified width and cost, not an all-order actual-prime classification. Neither the authenticated span nor the infinite leading-wall bound is obtained by these finite witnesses.
