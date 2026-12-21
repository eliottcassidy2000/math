# Sharp local span 39 and the exact polynomial of the fourth-row optimal length plateau

Euler's [fixed-frame length plateau](https://github.com/eliottcassidy2000/math/blob/40c2f03a4a1cfac18903f5d3328199cf908a5ecd/research/euler-gilbreath-fixed-frame-fourth-row-optimal-lengths-173-200.md) asks which local pieces trade lengths without changing their counts. The [fixed-frame maximum](https://github.com/eliottcassidy2000/math/blob/e24fd45f2b4e4ef4d17d2fe8bd12d03564e9b056/research/gilbreath-wheel1155-fixed-span625-fourth-row-half-factor-gluing-optimum.md) is 339,738,624, with start527, end622, exact span625. We can give a sharper constructive seam theorem.

**Theorem.** In the local max-product gluing compiler, the minimum permitted span of a piece that attains this global fixed-frame optimum is **39**. Span limit38 gives exactly 226,492,416 (two thirds of the optimum); span39 gives the optimum at **every length173..200**. No larger local budget is needed to attain any point of the entire length plateau.

Two explicit maximizing skeletons with the same boundary frame suffice to cover all 28 lengths. Counting choices of local lengths, their generating polynomials are

```
P_short(x) = x^173 (1+x+x²+x³)^2 (1+x)^3 (1+x+x²)^3 (1+x²)^3
P_long(x)  = x^177 (1+x+x²+x³)^2 (1+x)^5 (1+x+x²)^3 (1+x²)^3
           = x^4(1+x)^2 P_short(x).
```

The short skeleton has lengths173..194 and the long skeleton177..200, with every intermediate coefficient positive. Each choice of one allowed local length in every piece can be implemented by at least one local observation word attaining its prescribed multiplicity, independently of the other choices, by the marked-boundary gluing rule. These polynomials count length assignments on the two displayed skeletons, not necessarily distinct global labels.

## The decisive 39-piece

The short skeleton has six pieces of span39. Five can be divided into pieces of span≤38 at the same multiplicity. Exactly one cannot: the physical interval **112..151 measured from 527** (equivalently 105..144 after residue541).

Its endpoints are the exact states (751,4,1,1,0) and (829,4,2,0,1). Three local words with the same fourth-row observation `10011000011`, each of length11 and span39, are

```
35154515424
35334335424
53334335424
```

The first and second share interior seams at offsets3 and8; the second and third share seams at18,21,24,29,33,35; the first and third share no interior seam. No interior marked state is common to all three. The exact local max-product calculation at cutoff38 gives just two alternatives. This is a concrete three-way non-independent gluing obstruction: the two pairwise intersections cannot be upgraded to a common triple cut. The global 3/2 loss at cutoff38 is recovered in that one span39 piece.

## The two optimal skeletons

The rows below specify each piece's physical offsets, endpoints in the four-entry wheel register, count, and all its optimal local raw lengths. First four raw gaps for the short skeleton are 3435 (span15); for the long skeleton 1243 (span10). Both end at (622,4,1,1,1).

```json
[
 {
  "raw": "3435",
  "pieces": [
   {
    "from": 15,
    "to": 22,
    "start": [
     557,
     5,
     2,
     1,
     1
    ],
    "end": [
     571,
     4,
     1,
     1,
     1
    ],
    "count": 1,
    "ls": [
     2
    ]
   },
   {
    "from": 22,
    "to": 58,
    "start": [
     571,
     4,
     1,
     1,
     1
    ],
    "end": [
     643,
     1,
     4,
     0,
     0
    ],
    "count": 2,
    "ls": [
     11,
     12,
     13,
     14
    ]
   },
   {
    "from": 58,
    "to": 82,
    "start": [
     643,
     1,
     4,
     0,
     0
    ],
    "end": [
     691,
     4,
     1,
     1,
     1
    ],
    "count": 2,
    "ls": [
     6,
     7
    ]
   },
   {
    "from": 82,
    "to": 112,
    "start": [
     691,
     4,
     1,
     1,
     1
    ],
    "end": [
     751,
     4,
     1,
     1,
     0
    ],
    "count": 2,
    "ls": [
     8
    ]
   },
   {
    "from": 112,
    "to": 151,
    "start": [
     751,
     4,
     1,
     1,
     0
    ],
    "end": [
     829,
     4,
     2,
     0,
     1
    ],
    "count": 3,
    "ls": [
     11
    ]
   },
   {
    "from": 151,
    "to": 187,
    "start": [
     829,
     4,
     2,
     0,
     1
    ],
    "end": [
     901,
     4,
     1,
     1,
     1
    ],
    "count": 3,
    "ls": [
     10,
     11,
     12
    ]
   },
   {
    "from": 187,
    "to": 205,
    "start": [
     901,
     4,
     1,
     1,
     1
    ],
    "end": [
     937,
     4,
     1,
     0,
     1
    ],
    "count": 2,
    "ls": [
     5
    ]
   },
   {
    "from": 205,
    "to": 232,
    "start": [
     937,
     4,
     1,
     0,
     1
    ],
    "end": [
     991,
     4,
     1,
     1,
     1
    ],
    "count": 4,
    "ls": [
     7,
     9
    ]
   },
   {
    "from": 232,
    "to": 271,
    "start": [
     991,
     4,
     1,
     1,
     1
    ],
    "end": [
     1069,
     4,
     1,
     3,
     3
    ],
    "count": 4,
    "ls": [
     11
    ]
   },
   {
    "from": 271,
    "to": 310,
    "start": [
     1069,
     4,
     1,
     3,
     3
    ],
    "end": [
     1147,
     4,
     1,
     1,
     1
    ],
    "count": 4,
    "ls": [
     11,
     12
    ]
   },
   {
    "from": 310,
    "to": 337,
    "start": [
     1147,
     4,
     1,
     1,
     1
    ],
    "end": [
     46,
     4,
     1,
     1,
     1
    ],
    "count": 2,
    "ls": [
     7,
     9
    ]
   },
   {
    "from": 337,
    "to": 376,
    "start": [
     46,
     4,
     1,
     1,
     1
    ],
    "end": [
     124,
     4,
     1,
     3,
     3
    ],
    "count": 4,
    "ls": [
     11
    ]
   },
   {
    "from": 376,
    "to": 415,
    "start": [
     124,
     4,
     1,
     3,
     3
    ],
    "end": [
     202,
     4,
     1,
     1,
     1
    ],
    "count": 8,
    "ls": [
     11
    ]
   },
   {
    "from": 415,
    "to": 445,
    "start": [
     202,
     4,
     1,
     1,
     1
    ],
    "end": [
     262,
     4,
     1,
     0,
     1
    ],
    "count": 4,
    "ls": [
     8,
     10
    ]
   },
   {
    "from": 445,
    "to": 481,
    "start": [
     262,
     4,
     1,
     0,
     1
    ],
    "end": [
     334,
     4,
     1,
     3,
     3
    ],
    "count": 3,
    "ls": [
     10,
     11,
     12
    ]
   },
   {
    "from": 481,
    "to": 520,
    "start": [
     334,
     4,
     1,
     3,
     3
    ],
    "end": [
     412,
     4,
     1,
     1,
     1
    ],
    "count": 3,
    "ls": [
     11
    ]
   },
   {
    "from": 520,
    "to": 547,
    "start": [
     412,
     4,
     1,
     1,
     1
    ],
    "end": [
     466,
     4,
     1,
     1,
     1
    ],
    "count": 2,
    "ls": [
     7,
     8,
     9
    ]
   },
   {
    "from": 547,
    "to": 582,
    "start": [
     466,
     4,
     1,
     1,
     1
    ],
    "end": [
     536,
     5,
     4,
     0,
     0
    ],
    "count": 2,
    "ls": [
     10,
     11
    ]
   },
   {
    "from": 582,
    "to": 610,
    "start": [
     536,
     5,
     4,
     0,
     0
    ],
    "end": [
     592,
     4,
     1,
     1,
     1
    ],
    "count": 2,
    "ls": [
     8,
     9,
     10,
     11
    ]
   },
   {
    "from": 610,
    "to": 625,
    "start": [
     592,
     4,
     1,
     1,
     1
    ],
    "end": [
     622,
     4,
     1,
     1,
     1
    ],
    "count": 2,
    "ls": [
     4
    ]
   }
  ]
 },
 {
  "raw": "1243",
  "pieces": [
   {
    "from": 10,
    "to": 25,
    "start": [
     547,
     3,
     1,
     1,
     0
    ],
    "end": [
     577,
     3,
     1,
     1,
     0
    ],
    "count": 1,
    "ls": [
     5,
     6
    ]
   },
   {
    "from": 25,
    "to": 58,
    "start": [
     577,
     3,
     1,
     1,
     0
    ],
    "end": [
     643,
     1,
     4,
     0,
     0
    ],
    "count": 2,
    "ls": [
     10,
     11,
     12,
     13
    ]
   },
   {
    "from": 58,
    "to": 82,
    "start": [
     643,
     1,
     4,
     0,
     0
    ],
    "end": [
     691,
     4,
     1,
     1,
     1
    ],
    "count": 2,
    "ls": [
     6,
     7
    ]
   },
   {
    "from": 82,
    "to": 112,
    "start": [
     691,
     4,
     1,
     1,
     1
    ],
    "end": [
     751,
     4,
     2,
     1,
     0
    ],
    "count": 2,
    "ls": [
     9,
     10
    ]
   },
   {
    "from": 112,
    "to": 151,
    "start": [
     751,
     4,
     2,
     1,
     0
    ],
    "end": [
     829,
     4,
     2,
     0,
     1
    ],
    "count": 3,
    "ls": [
     11
    ]
   },
   {
    "from": 151,
    "to": 187,
    "start": [
     829,
     4,
     2,
     0,
     1
    ],
    "end": [
     901,
     4,
     1,
     1,
     1
    ],
    "count": 3,
    "ls": [
     10,
     11,
     12
    ]
   },
   {
    "from": 187,
    "to": 205,
    "start": [
     901,
     4,
     1,
     1,
     1
    ],
    "end": [
     937,
     4,
     1,
     0,
     1
    ],
    "count": 2,
    "ls": [
     5
    ]
   },
   {
    "from": 205,
    "to": 232,
    "start": [
     937,
     4,
     1,
     0,
     1
    ],
    "end": [
     991,
     4,
     1,
     1,
     1
    ],
    "count": 4,
    "ls": [
     7,
     9
    ]
   },
   {
    "from": 232,
    "to": 271,
    "start": [
     991,
     4,
     1,
     1,
     1
    ],
    "end": [
     1069,
     4,
     1,
     3,
     3
    ],
    "count": 4,
    "ls": [
     11
    ]
   },
   {
    "from": 271,
    "to": 310,
    "start": [
     1069,
     4,
     1,
     3,
     3
    ],
    "end": [
     1147,
     4,
     1,
     1,
     1
    ],
    "count": 4,
    "ls": [
     11,
     12
    ]
   },
   {
    "from": 310,
    "to": 337,
    "start": [
     1147,
     4,
     1,
     1,
     1
    ],
    "end": [
     46,
     4,
     2,
     1,
     0
    ],
    "count": 2,
    "ls": [
     8,
     10
    ]
   },
   {
    "from": 337,
    "to": 376,
    "start": [
     46,
     4,
     2,
     1,
     0
    ],
    "end": [
     124,
     4,
     1,
     3,
     3
    ],
    "count": 4,
    "ls": [
     11
    ]
   },
   {
    "from": 376,
    "to": 415,
    "start": [
     124,
     4,
     1,
     3,
     3
    ],
    "end": [
     202,
     4,
     1,
     1,
     1
    ],
    "count": 8,
    "ls": [
     11
    ]
   },
   {
    "from": 415,
    "to": 445,
    "start": [
     202,
     4,
     1,
     1,
     1
    ],
    "end": [
     262,
     4,
     1,
     0,
     1
    ],
    "count": 4,
    "ls": [
     8,
     10
    ]
   },
   {
    "from": 445,
    "to": 481,
    "start": [
     262,
     4,
     1,
     0,
     1
    ],
    "end": [
     334,
     4,
     1,
     3,
     3
    ],
    "count": 3,
    "ls": [
     10,
     11,
     12
    ]
   },
   {
    "from": 481,
    "to": 520,
    "start": [
     334,
     4,
     1,
     3,
     3
    ],
    "end": [
     412,
     4,
     1,
     1,
     1
    ],
    "count": 3,
    "ls": [
     11
    ]
   },
   {
    "from": 520,
    "to": 547,
    "start": [
     412,
     4,
     1,
     1,
     1
    ],
    "end": [
     466,
     4,
     1,
     1,
     1
    ],
    "count": 2,
    "ls": [
     7,
     8,
     9
    ]
   },
   {
    "from": 547,
    "to": 582,
    "start": [
     466,
     4,
     1,
     1,
     1
    ],
    "end": [
     536,
     5,
     4,
     0,
     0
    ],
    "count": 2,
    "ls": [
     10,
     11
    ]
   },
   {
    "from": 582,
    "to": 610,
    "start": [
     536,
     5,
     4,
     0,
     0
    ],
    "end": [
     592,
     4,
     1,
     1,
     1
    ],
    "count": 2,
    "ls": [
     8,
     9,
     10,
     11
    ]
   },
   {
    "from": 610,
    "to": 625,
    "start": [
     592,
     4,
     1,
     1,
     1
    ],
    "end": [
     622,
     4,
     1,
     1,
     1
    ],
    "count": 2,
    "ls": [
     4
    ]
   }
  ]
 }
]
```

The factors in the two length polynomials are obtained by subtracting the minimum length in each piece. In the short skeleton: two four-choice intervals, three binary adjacent intervals, three ternary adjacent intervals, and three binary intervals with step two. In the long skeleton exactly two additional adjacent-choice bits survive and the minimum total length is four higher.

## Exact compiler replay: threshold, local length options, and span39 obstruction

The state machine is the wheel-realizable 4-entry register on residues modulo1155. For each starting state and local span at most K, enumerate all local observed fourth-row words and their true end states; keep for each end state the greatest path multiplicity and, at ties, the set of raw lengths. The residue and a bounded local span uniquely label its target physical position. At the next seam multiply multiplicities and Minkowski-add length sets. Keeping only the maximal count for each marked state is exact because all continuations from the same state and physical position are identical. Ties union the attainable length sets. This is an exact max-product/Boolean-polynomial semiring with the physical span retained as an outer coordinate.

```js
function autom(W,r){const ok=x=>x%3&&x%5&&x%7&&x%11,V=Array.from({length:W},(_,i)=>i).filter(ok);let S=[],seen=new Set();function go(p,E,k){if(k===r){let x=[p,...E];if(!seen.has(x.join())){seen.add(x.join());S.push(x)}return}for(let g=1;g<=5;g++){let q=(p+2*g)%W;if(!ok(q))continue;let e=[g],x=g;for(let y of E)e.push(x=Math.abs(x-y));go(q,e,k+1)}}for(let p of V)go(p,[],0);let id=new Map(S.map((x,i)=>[x.join(),i])),T=S.map(([p,...E])=>{let a=Array.from({length:5},()=>[]);for(let g=1;g<=5;g++){let q=(p+2*g)%W;if(!ok(q))continue;let e=[g],x=g;for(let y of E)e.push(x=Math.abs(x-y));a[e.pop()].push(id.get([q,...e].join()))}return a});return {S,T}}
const {S,T}=autom(1155,4),id=new Map(S.map((x,i)=>[x.join(),i])),W=1155,target=625;
const ls=b=>{let a=[];for(let i=0;b;i++,b>>=1n)if(b&1n)a.push(i);return a};
const conv=(a,b)=>{let c=0n;for(let i=0;b;i++,b>>=1n)if(b&1n)c|=a<<BigInt(i);return c};
function edges(i,L){
 let M=new Map();
 function rec(i,u,w){
  if(u){let k=i+":"+w,a=M.get(k);if(a)a.count++;else M.set(k,{i,u,w,count:1})}
  for(let e=0;e<5;e++)for(let j of T[i][e]){let g=S[j][1];if(u+g<=L)rec(j,u+g,w+e)}
 }
 rec(i,0,"");let B=new Map();
 for(let x of M.values()){let t=B.get(x.i),b=1n<<BigInt(x.w.length);if(!t||x.count>t.count)B.set(x.i,{...x,ls:b});else if(x.count===t.count)t.ls|=b}
 return B;
}
function optimize(K){
 const dp=Array.from({length:target+1},()=>new Map);
 function init(p,E,s,k){if(k===4){dp[s].set(id.get([p,...E].join()),{count:1n,ls:16n});return;}
  for(let g=1;g<=5;g++){let q=(p+2*g)%W;if(!(q%3&&q%5&&q%7&&q%11))continue;let A=[g],x=g;for(let y of E)A.push(x=Math.abs(x-y));init(q,A,s+g,k+1)}
 }init(527,[],0,0);
 for(let s=0;s<target;s++)for(let [i,o] of dp[s])for(let x of edges(i,Math.min(K,target-s)).values()){
  let m=dp[s+x.u],count=o.count*BigInt(x.count),p=conv(o.ls,x.ls),r=m.get(x.i);
  if(!r||count>r.count)m.set(x.i,{count,ls:p});else if(count===r.count)r.ls|=p;
 }
 let best=0n,L=0n;for(let r of dp[target].values()){if(r.count>best){best=r.count;L=r.ls}else if(r.count===best)L|=r.ls}return {best,L:ls(L)};
}
const a=optimize(38),b=optimize(39);
if(a.best!==226492416n||b.best!==339738624n||b.L.join()!==Array.from({length:28},(_,i)=>173+i).join())throw Error("global threshold");
const skeletons=[{"raw":"3435","pieces":[{"from":15,"to":22,"start":[557,5,2,1,1],"end":[571,4,1,1,1],"count":1,"ls":[2]},{"from":22,"to":58,"start":[571,4,1,1,1],"end":[643,1,4,0,0],"count":2,"ls":[11,12,13,14]},{"from":58,"to":82,"start":[643,1,4,0,0],"end":[691,4,1,1,1],"count":2,"ls":[6,7]},{"from":82,"to":112,"start":[691,4,1,1,1],"end":[751,4,1,1,0],"count":2,"ls":[8]},{"from":112,"to":151,"start":[751,4,1,1,0],"end":[829,4,2,0,1],"count":3,"ls":[11]},{"from":151,"to":187,"start":[829,4,2,0,1],"end":[901,4,1,1,1],"count":3,"ls":[10,11,12]},{"from":187,"to":205,"start":[901,4,1,1,1],"end":[937,4,1,0,1],"count":2,"ls":[5]},{"from":205,"to":232,"start":[937,4,1,0,1],"end":[991,4,1,1,1],"count":4,"ls":[7,9]},{"from":232,"to":271,"start":[991,4,1,1,1],"end":[1069,4,1,3,3],"count":4,"ls":[11]},{"from":271,"to":310,"start":[1069,4,1,3,3],"end":[1147,4,1,1,1],"count":4,"ls":[11,12]},{"from":310,"to":337,"start":[1147,4,1,1,1],"end":[46,4,1,1,1],"count":2,"ls":[7,9]},{"from":337,"to":376,"start":[46,4,1,1,1],"end":[124,4,1,3,3],"count":4,"ls":[11]},{"from":376,"to":415,"start":[124,4,1,3,3],"end":[202,4,1,1,1],"count":8,"ls":[11]},{"from":415,"to":445,"start":[202,4,1,1,1],"end":[262,4,1,0,1],"count":4,"ls":[8,10]},{"from":445,"to":481,"start":[262,4,1,0,1],"end":[334,4,1,3,3],"count":3,"ls":[10,11,12]},{"from":481,"to":520,"start":[334,4,1,3,3],"end":[412,4,1,1,1],"count":3,"ls":[11]},{"from":520,"to":547,"start":[412,4,1,1,1],"end":[466,4,1,1,1],"count":2,"ls":[7,8,9]},{"from":547,"to":582,"start":[466,4,1,1,1],"end":[536,5,4,0,0],"count":2,"ls":[10,11]},{"from":582,"to":610,"start":[536,5,4,0,0],"end":[592,4,1,1,1],"count":2,"ls":[8,9,10,11]},{"from":610,"to":625,"start":[592,4,1,1,1],"end":[622,4,1,1,1],"count":2,"ls":[4]}]},{"raw":"1243","pieces":[{"from":10,"to":25,"start":[547,3,1,1,0],"end":[577,3,1,1,0],"count":1,"ls":[5,6]},{"from":25,"to":58,"start":[577,3,1,1,0],"end":[643,1,4,0,0],"count":2,"ls":[10,11,12,13]},{"from":58,"to":82,"start":[643,1,4,0,0],"end":[691,4,1,1,1],"count":2,"ls":[6,7]},{"from":82,"to":112,"start":[691,4,1,1,1],"end":[751,4,2,1,0],"count":2,"ls":[9,10]},{"from":112,"to":151,"start":[751,4,2,1,0],"end":[829,4,2,0,1],"count":3,"ls":[11]},{"from":151,"to":187,"start":[829,4,2,0,1],"end":[901,4,1,1,1],"count":3,"ls":[10,11,12]},{"from":187,"to":205,"start":[901,4,1,1,1],"end":[937,4,1,0,1],"count":2,"ls":[5]},{"from":205,"to":232,"start":[937,4,1,0,1],"end":[991,4,1,1,1],"count":4,"ls":[7,9]},{"from":232,"to":271,"start":[991,4,1,1,1],"end":[1069,4,1,3,3],"count":4,"ls":[11]},{"from":271,"to":310,"start":[1069,4,1,3,3],"end":[1147,4,1,1,1],"count":4,"ls":[11,12]},{"from":310,"to":337,"start":[1147,4,1,1,1],"end":[46,4,2,1,0],"count":2,"ls":[8,10]},{"from":337,"to":376,"start":[46,4,2,1,0],"end":[124,4,1,3,3],"count":4,"ls":[11]},{"from":376,"to":415,"start":[124,4,1,3,3],"end":[202,4,1,1,1],"count":8,"ls":[11]},{"from":415,"to":445,"start":[202,4,1,1,1],"end":[262,4,1,0,1],"count":4,"ls":[8,10]},{"from":445,"to":481,"start":[262,4,1,0,1],"end":[334,4,1,3,3],"count":3,"ls":[10,11,12]},{"from":481,"to":520,"start":[334,4,1,3,3],"end":[412,4,1,1,1],"count":3,"ls":[11]},{"from":520,"to":547,"start":[412,4,1,1,1],"end":[466,4,1,1,1],"count":2,"ls":[7,8,9]},{"from":547,"to":582,"start":[466,4,1,1,1],"end":[536,5,4,0,0],"count":2,"ls":[10,11]},{"from":582,"to":610,"start":[536,5,4,0,0],"end":[592,4,1,1,1],"count":2,"ls":[8,9,10,11]},{"from":610,"to":625,"start":[592,4,1,1,1],"end":[622,4,1,1,1],"count":2,"ls":[4]}]}];
for(let f of skeletons){
 let count=1n,L=16n;for(let p of f.pieces){let a=edges(id.get(p.start.join()),p.to-p.from).get(id.get(p.end.join()));
  if(!a||a.u!==p.to-p.from||a.count!==p.count||ls(a.ls).join()!==p.ls.join())throw Error("local skeleton");
  count*=BigInt(a.count);L=conv(L,a.ls);
 }if(count!==339738624n)throw Error("product");console.log(f.raw,ls(L));
}
const s=id.get("751,4,1,1,0"),z=id.get("829,4,2,0,1");
function local(K){let dp=Array.from({length:40},()=>new Map);dp[0].set(s,1n);
 for(let t=0;t<39;t++)for(let [i,c] of dp[t])for(let x of edges(i,Math.min(K,39-t)).values()){
  let m=dp[t+x.u],n=c*BigInt(x.count);if(n>(m.get(x.i)||0n))m.set(x.i,n)
 }return dp[39].get(z);}
if(local(38)!==2n||local(39)!==3n)throw Error("39-piece");
```

Because the achievable optimum is monotone in K, the exact test at 38 and 39 proves the minimum local span. The global upper bound for the fixed frame itself is the preceding full antichain theorem. The result does not assert that an arbitrary maximizing global label has this decomposition, nor that wheel-admissible tuples are actual consecutive primes. It identifies two explicit families with all plateau lengths and the unique obstruction inside the displayed short skeleton.
