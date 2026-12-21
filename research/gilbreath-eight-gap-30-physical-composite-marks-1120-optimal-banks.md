# Thirty named composite positions: the exact physical companion of the three-prime wheel

The [span + wheel theorem](https://github.com/eliottcassidy2000/math/blob/3cab4f2bbae1d2435e204d6427bec0353951cd27/research/gilbreath-eight-gap-single-span-simplex-three-prime-wheel.md) and the [three indispensable guards](https://github.com/eliottcassidy2000/math/blob/ba02dfe92d2c03ed8fc56944de12b32786155249/research/gauss-gilbreath-eight-gap-wheel-three-unique-guards.md) distinguish a global prime-divisibility guard from a *physical mark* at one named composite position. A mark in this note is a certified exclusion only, not a certificate that a positive prime site must be included.

**Theorem (exact finite census).** In the same eight-gap span model, the minimum universal bank of named composite exclusions is **30**. There are exactly **1120** minimum banks. Of those 30 marks, **20** occur in every optimum. The result is unchanged if the last endpoint is required to equal the actual eighth subsequent prime rather than merely lie inside its span. Prefixes after 44 are safe without any marks by the preceding theorem (through the million-prefix panel).

One minimum bank:
```
9 15 21 25 27 33 35 39 45 49 51 55 57 63 65 75 77 85 87 91
95 111 115 117 119 141 143 145 183 201
```

The 20 common sites are
```
9 15 21 25 27 33 35 39 45 49 51 57 65 75 77 91 95 111 115 183
```

Adjoin four independent optional choices:
- Four sites on {55,63,69,81,85,87}: the eight choices are {55,63,81,85}, {55,63,85,87}, {55,69,81,85}, {55,69,81,87}, {55,69,85,87}, {63,69,81,85}, {63,69,81,87}, {63,69,85,87}.
- Two sites on {117,119,121,123,125}: choose one of {117,119}, {117,123}, {117,125}, {119,121}, {119,125}.
- Any three sites on {141,143,145,147}.
- Any one site on {201,203,205,207,245,247,249}.

The Cartesian product has 8·5·4·7=1120 banks, each of size 20+4+2+3+1=30. This is a concrete metagraph tiling/marked-hypergraph dictionary: optimal repairs factor into four local symmetry classes even though the original valid-tape counts are not independent across windows.

## Exact transversal construction

A bad eight-gap tape has a nonempty support consisting of its composite endpoints. To reject it using composite marks, the bank must intersect that support. Conversely a bank meeting every bad support is sufficient. Thus this is a hitting-set problem with physical integer labels, rather than an unmarked count or a prime-wheel projection.

Eleven singleton supports are forced:
```
9 15 21 25 27 33 35 39 45 49 51
```
Each singleton already has a bad exact-endpoint tape made from seven true prime sites and that single composite. Remove all tapes hitting these eleven forced positions. The remaining 10,536,591 tapes have 1,675 distinct bad supports; deleting supersets leaves **224 inclusion-minimal supports**, with cardinality census 37,32,92,44,18,1 at sizes 2 through 7. All 224 again have exact-endpoint witnesses. Therefore the upper certificate and the lower obstruction use the same labelled support system, even when the span condition is tightened.

The residual incidence hypergraph has three connected components of sizes 33,9,7, carrying 220,3,1 edges. Their minimum transversals have sizes 17,1,1 and counts 160,1,7. The 33-vertex component further factors as the eight-by-five-by-four optional choices above. Eleven forced sites plus these component costs give 30.

## Replay

The following exact enumeration computes the minimal-support hypergraph and all minimum banks. The early window endpoint is the only future bound in the model. Knowledge of the actual eight primes here is used solely to label true versus composite sites in the *proof of optimality*, not as extra information in a generic hypothetical tape.

```js
const P=[];for(let z=3;z<400;z+=2)if(Array.from({length:Math.floor(Math.sqrt(z))-1},(_,i)=>i+2).every(d=>z%d))P.push(z);
const rows=[];let E=[];
function emit(d,x){let v=[x];for(let y of d){x=Math.abs(x-y);v.push(x)}return v}
for(let n=0;n<=44;n++){if(n)E=emit(E,(P[n]-P[n-1])/2);rows.push({n,p:P[n],P:P.slice(n+1,n+9),S:(P[n+8]-P[n])/2,E})}
function bad(row,pts){let d=row.E,p=row.p;for(let z of pts){d=emit(d,(z-p)/2);p=z;if(d.at(-1)>1)return true}return false}
const forced=new Set();
for(let r of rows)for(let z=r.p+2;z<r.P.at(-1);z+=2)if(!r.P.includes(z))for(let j=0;j<7;j++)if(bad(r,r.P.filter((_,i)=>i!==j).concat(z).sort((a,b)=>a-b)))forced.add(z);
if([...forced].sort((a,b)=>a-b).join()!=="9,15,21,25,27,33,35,39,45,49,51")throw Error("singleton");
let count=0,supports=new Map();
for(let row of rows){let {p,S,E,P}=row,A=[];for(let i=1;i<=S;i++)if(!forced.has(p+2*i))A.push(i);
 function rec(d,k,j,last,pts,err){if(k===8){count++;if(err){let a=pts.filter(x=>!P.includes(x));supports.set(a.join(),a)}return}
  for(let i=j;i<=A.length-(8-k);i++){let v=emit(d,A[i]-last);rec(v,k+1,i+1,A[i],pts.concat(p+2*A[i]),err||v.at(-1)>1)}}
 rec(E,0,0,0,[],false);
}
if(count!==10536591||supports.size!==1675)throw Error("support enumeration");
let M=[];for(let e of [...supports.values()].sort((a,b)=>a.length-b.length||a[0]-b[0]))if(!M.some(f=>f.every(x=>e.includes(x))))M.push(e);
if(M.length!==224)throw Error("minimal support");
function exact(e){for(let r of rows){if(!e.every(z=>z>r.p&&z<r.P.at(-1)))continue;let a=r.P.slice(0,-1),last=r.P.at(-1),need=7-e.length;
 function rec(j,k,pts){if(k===need)return bad(r,pts.concat(e,last).sort((a,b)=>a-b));for(let i=j;i<=a.length-(need-k);i++)if(rec(i+1,k+1,pts.concat(a[i])))return true;return false}
 if(rec(0,0,[]))return true;}return false}
if(!M.every(exact))throw Error("exact endpoint witness");
let V=[...new Set(M.flat())].sort((a,b)=>a-b),seen=new Set(),comps=[];
for(let v of V)if(!seen.has(v)){let Q=[v];seen.add(v);for(let i=0;i<Q.length;i++)for(let e of M)if(e.includes(Q[i]))for(let w of e)if(!seen.has(w)){seen.add(w);Q.push(w)}comps.push(Q.sort((a,b)=>a-b))}
let out=[];
for(let V of comps){
 let E=M.filter(e=>e.every(x=>V.includes(x))).map(e=>e.map(x=>V.indexOf(x))),B=E.map((_,i)=>1n<<BigInt(i)),A=V.map((_,v)=>E.reduce((m,e,i)=>e.includes(v)?m|B[i]:m,0n)),VB=V.map((_,i)=>1n<<BigInt(i)),memo=new Map();
 function low(s){if(!s)return 0;if(memo.has(s))return memo.get(s);let j=0;while(!(s&B[j]))j++;let best=999;for(let v of E[j])best=Math.min(best,1+low(s&~A[v]));memo.set(s,best);return best}
 let banks=[];function rec(s,forbid,k,pick){if(!s){if(!k)banks.push(pick);return}if(k<=0||low(s)>k)return;let opts=null;for(let i=0;i<E.length;i++)if(s&B[i]){let a=E[i].filter(v=>!(forbid&VB[v]));if(!a.length)return;if(opts===null||a.length<opts.length)opts=a;if(opts.length===1)break}let f=forbid;for(let v of opts){rec(s&~A[v],f,k-1,pick|VB[v]);f|=VB[v]}}
 let all=(1n<<BigInt(E.length))-1n,k=low(all);rec(all,0n,k,0n);
 let common=V.filter((_,i)=>banks.every(b=>b&VB[i]));
 out.push({V,edges:E.length,k,count:banks.length,common,banks});
}
if(out.map(x=>x.k).join()!=="17,1,1"||out.map(x=>x.count).join()!=="160,1,7")throw Error("minimum");
console.log(out.map(({banks,...r})=>r));
```

For the first component, projecting its 160 banks onto the three stated optional groups gives 8,5,4 distinct restrictions. Their product is 160, so every combination occurs and there are no further hidden couplings; this proves the advertised factorization. The recurrences are exact because every cover must contain some vertex of an uncovered edge. Branching in order and forbidding its preceding vertices uniquely assigns each minimum cover to its first selected vertex of that edge.

This is an exclusion-only optimization on a finite prime panel. A mixed bank that also certifies actual interior prime inclusions is a different, potentially cheaper problem.

## A literal tournament-Euler cycle dictionary (1120)

The prior [tournament Euler product census](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/euler_product_tournament_s291.out) records multiplicity 1120 for cycle type (1,1,3,3) at n=8. This is not just a count match: the four optimal-repair registers have a reversible cycle-type address with the identical 8×5×4×7 factors.

Label eight vertices as the seven-cycle Z/7 plus a vertex at infinity. An unordered pair of fixed vertices has 4×7 choices: either infinity and one cyclic label (class zero), or a pair on the seven-cycle at unsigned distance 1, 2 or 3 with unique forward starting label. After removing the fixed pair, order the six remaining labels in a fixed way and distinguish the least. The triple containing this least label is selected by a pair among the other five; regard those five as a five-cycle. Such a pair is uniquely a starting label (five choices) and an unsigned distance 1 or 2. Each of the two triples has two distinct cyclic orientations. Hence the remaining factors are 5 and 2×2×2=8. Explicitly match the ordered list of eight optional repair patterns to the three bits (distance choice, two orientations), the five-pattern register to the five-cycle starting label, the four-pattern register to the fixed-pair distance class, and the seven-pattern register to the seven-cycle label.

This gives an explicit reversible bijection between the 1120 optimal banks and the 1120 permutations of cycle type (1,1,3,3), using marked cyclic charts, not an assertion that the repair hypergraph is literally a permutation group. The 7-cycle and 5-cycle, plus two oriented 3-cycles and two fixed points, give a clean combinatorial interpretation of the old 3→5→7 tournament geometry in this finite certificate.
