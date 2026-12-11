# Six-terminal connected packet splicing has 65 explicit Hall cuts

2026-12-11. [Hadamard's four-terminal Hajós interface](hadamard_hajos_four_terminal_packet_hall_20261211.md) stores a three-way matching-type mark for two disjoint paths. For six terminals, take valid packets of three pairwise internally and terminal-disjoint paths with distinct ports. A packet marks a perfect matching of the six ports, giving fifteen possible types. Across a two-side splice, one packet pair forms a single cycle if and only if their two matchings share **no** port edge: the alternating 2-regular graph can only split as 2+4 or 2+2+2, and either split uses a shared edge.

Suppose prescribed inventories of these fifteen types on each side each total K, with multiplicities d and d'. Existence of a complete pairwise splice into K connected cycles is equivalent to the following 65 marked inequalities. For each listed ordered rectangle (A,B), impose

    sum_(M in A) d_M + sum_(M in B) d'_M ≤ K.

The rectangles are:

* For each of the 15 types M, the singleton {M} against all seven matchings sharing an edge with it, in both side orders (30 cuts).
* For each of the 15 port edges e, the three matchings containing e against the same three matchings (15 cuts).
* For each of the 10 unordered splits of the ports into two triples, the three even matchings of the complete bipartite port graph against the three odd matchings, in both side orders (20 cuts). The choice of labelling the triples swaps the two names at most.

Here a packet inventory is already provided. The test does not assert existence of an edge-disjoint local packet decomposition, or the general Hajós conjecture.

## Hall and the exact finite certificate

The disallowed pairs are precisely the shared-edge relation. An incompatibility rectangle is maximal iff its second side is the intersection of all first-side incompatibility neighborhoods and its first side is the analogous intersection from the second side. Hall's transportation inequalities reduce to all such maximal rectangles by inclusion and nonnegative inventories. Empty rectangles give only the fixed total K.

The stated star and bipartite rectangles are immediately incompatible. For the latter, matchings identify with S₃ bijections; opposite parity has relative permutation a transposition, which fixes one label and thus shares an edge. The following independent closure scan checks all 2^15 type subsets and verifies exactly the advertised rectangles. It uses labelled ports, so no automorphism assumption enters the census.

```js
function matching(S){
 if(!S.length)return [[]];
 return S.slice(1).flatMap(j=>matching(S.filter(x=>x!==S[0]&&x!==j)).map(A=>[10*S[0]+j,...A]));
}
const V=matching([0,1,2,3,4,5]),F=(1<<V.length)-1;
const mask=f=>V.reduce((a,x,i)=>a|(f(x,i)?1<<i:0),0);
const N=V.map(x=>mask(y=>x.some(a=>y.includes(a))));
const meet=a=>N.reduce((b,n,i)=>(a>>i&1)?b&n:b,F);
let actual=new Set(),expected=new Set();
function put(a,b){expected.add(a+","+b);}
for(let i=0;i<V.length;i++){put(1<<i,N[i]);put(N[i],1<<i);}
for(let i=0;i<6;i++)for(let j=i+1;j<6;j++){const a=mask(x=>x.includes(10*i+j));put(a,a);}
for(let I=1;I<64;I+=2){
 const X=[],Y=[];for(let j=0;j<6;j++)(I>>j&1?X:Y).push(j);
 if(X.length!==3)continue;
 const chi=x=>{
  const B=[];for(const u of X){
   const e=x.find(t=>Math.floor(t/10)===u||t%10===u),v=Math.floor(e/10)===u?e%10:Math.floor(e/10);
   B.push(Y.indexOf(v));
  }
  if(B.includes(-1))return -1;
  return ((B[0]>B[1])+(B[0]>B[2])+(B[1]>B[2]))%2;
 };
 const a=mask(x=>chi(x)===0),b=mask(x=>chi(x)===1);put(a,b);put(b,a);
}
for(let a=1;a<=F;a++){const b=meet(a);if(b&&meet(b)===a)actual.add(a+","+b);}
if(actual.size!==65||expected.size!==65||[...actual].some(z=>!expected.has(z)))throw Error("closure census");
```

The three cuts at four ports come from incompatible singletons. Six ports add a new 3+3 parity cut that cannot be represented merely by checking individual perfect-matching capacities.
