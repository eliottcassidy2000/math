# Exact multiplicity of simultaneously sharp actual-prime banks, every positive fault distance at 5–11 gaps

Following [Fermat's full actual-prime budget frontier](https://github.com/eliottcassidy2000/math/blob/19ca2ef8946f2751912c5067fdec432aec9f4b00/research/fermat-gilbreath-all-fixed-fault-frontiers-five-through-eleven-gaps.md), [Euclid's exact width-two count](https://github.com/eliottcassidy2000/math/blob/feb66dbe98df471083c08b5ef25ea142469eda55/research/euclid-gilbreath-trusted-span-width-two-complete-optimal-bank-count.md), and [Cauchy's nine actual eleven-gap defective-cut witnesses](https://github.com/eliottcassidy2000/math/blob/a6b8a8879ecdadd5f70b5e5002b99451b2345355/research/cauchy-gilbreath-sharp-width-all-defective-cuts-actual-prime-witnesses.md), we count **all** actual-prime apex-only banks attaining both optimal number and optimal maximum paid interval length with trusted span and ordered mod12 labels. This is more than counting reconstructing banks alone.

For L gaps and required distance d=2t+e+1>=2, sharp cost is ceil(Ld/2) and width d−1 for d<L, with full bank compulsory at d=L. Here is the complete exact multiplicity table, counting named physical edge sets, not isomorphism classes:

| L | d=2,...,L, in order |
|---|---|
| 5 | 1, 3, 4, 1 |
| 6 | 1, 2, 5, 8, 1 |
| 7 | 1, 8, 7, 66, 16, 1 |
| 8 | 1, 2, 14, 48, 123, 32, 1 |
| 9 | 1, 13, 37, 543, 492, 3016, 64, 1 |
| 10 | 1, 2, 88, 412, 1790, 6848, 5790, 128, 1 |
| 11 | 1, 18, 188, 11532, 7951, 244839, 120686, 209145, 256, 1 |

The d=3 rows agree with Euclid's independent all-depth theorem and subsequent actual-prime closure at L=6–10. At d=4 there are 2 defective degree-feasible banks at L=10, and four at L=11; every bad bank has a literal opposing-apex pair. The counts 5,7,14,37,88 for L=6,..,10 are new intermediate rows. All higher distances follow from the following general high-density theorem instead of an exhaustive cut proof.

## 1. New general theorem: when density alone certifies all cuts

For any L and d>=4 with d>=floor(L/2), consider a contracted graph of physical intervals of maximum length d−1, with minimum degree at least d. Then every nontrivial cut has at least d edges. This theorem needs neither optimal total size nor actual prime data.

Indeed, take the smaller shore of size s<=floor(L/2)<=d. After fusing endpoints there is only one vertex R incident to possible parallel edges. Vertex j can have two physical edges to R only if j<=d−1 and L−j<=d−1, giving at most K=max(0,2d−L−1) duplicated neighbor labels. If R is absent from the small shore, its internal edge count is at most binom(s,2), so the cut has at least s(d−s+1)>=d. If R is present, its internal edge count is at most binom(s,2)+min(s−1,K). Thus
```
cut >= s(d−s+1) − 2 min(s−1,K).
```
For s<=d−2 this exceeds or equals d since (s−1)(d−s)>=2(s−1). For s=d−1 the inequality s<=floor(L/2) implies L>=2d−2, so K<=1 and d−2>=2. For s=d it implies L>=2d, so K=0. These cover every case, including s=1.

In particular for 5<=L<=11 every d>=5 is in this degree-only regime. At d=4, L<=9 also qualifies. The only d=4 exceptions needing literal cut witnesses are L=10,11.

There is a second uniform formula: at d=L−1 and L>=5 the exact number of sharp-width, degree-feasible banks is **2^(L−3)**. The available intervals omit the full span and the two length-(L−1) edges. Every interior site at distance one from an endpoint already has degree L−1 and loses nothing. Each of the other L−3 interior sites must lose one read. The fused endpoint must lose L−3 reads, forcing every deleted edge to touch it. Each middle site independently chooses which of its two physical endpoint edges to delete. After deletion the contracted graph is exactly K_L: the only variation is which physical endpoint realizes a given quotient edge. This proves the claim uniformly for unrestricted tapes and for any actual-prime length with the literal singleton and fused-endpoint lower-bound witnesses.

## 2. Actual nonsingleton witnesses

The required d=3 and d=4 defective cuts in this range all consist of a contiguous set of interior prefix sites (a,b], i.e. two compensating changes at half-gap indices a,b. We independently recovered all ten width-two witnesses at L=8,9,10 and eight of Cauchy's nine eleven-gap pairs, and used his remaining verified pair at L=11,a=6,b=10. The extra two width-three pairs at L=10 are included. All 42 windows below (4,390 integer positions) were independently trial-divided. The gap labels a,b are zero-based.
```json
[{"L":8,"a":0,"b":4,"starts":[128767,206923],"tapes":[[23,3,6,1,2,10,2,6],[5,3,6,1,20,10,2,6]],"apices":[7,1]},{"L":8,"a":3,"b":7,"starts":[48481,137353],"tapes":[[3,2,3,13,2,3,3,1],[3,2,3,7,2,3,3,7]],"apices":[6,0]},{"L":9,"a":0,"b":4,"starts":[289169,513977],"tapes":[[1,5,4,2,10,14,1,3,2],[7,5,4,2,4,14,1,3,2]],"apices":[5,1]},{"L":9,"a":0,"b":5,"starts":[476009,663581],"tapes":[[7,2,1,5,1,9,11,3,1],[1,2,1,5,1,15,11,3,1]],"apices":[0,2]},{"L":9,"a":3,"b":8,"starts":[995329,2019001],"tapes":[[5,1,3,8,3,4,2,3,6],[5,1,3,2,3,4,2,3,12]],"apices":[1,5]},{"L":9,"a":4,"b":8,"starts":[234961,1855741],"tapes":[[3,5,1,5,7,2,1,2,15],[3,5,1,5,19,2,1,2,3]],"apices":[2,8]},{"L":10,"a":0,"b":6,"starts":[2918477,5428637],"tapes":[[1,6,5,3,6,1,8,12,1,2],[7,6,5,3,6,1,2,12,1,2]],"apices":[0,2]},{"L":10,"a":0,"b":4,"starts":[230221,577849],"tapes":[[3,3,3,9,8,4,5,6,3,1],[9,3,3,9,2,4,5,6,3,1]],"apices":[2,0]},{"L":10,"a":5,"b":9,"starts":[464749,2362729],"tapes":[[2,7,2,1,2,12,1,3,2,3],[2,7,2,1,2,6,1,3,2,9]],"apices":[4,2]},{"L":10,"a":3,"b":9,"starts":[786881,9412973],"tapes":[[3,1,6,15,3,2,4,5,6,4],[3,1,6,9,3,2,4,5,6,10]],"apices":[4,0]},{"L":11,"a":0,"b":6,"starts":[9462457,15671749],"tapes":[[8,7,12,3,2,9,16,3,5,6,1],[2,7,12,3,2,9,22,3,5,6,1]],"apices":[0,2]},{"L":11,"a":0,"b":7,"starts":[1704893,42173333],"tapes":[[13,5,1,6,5,4,5,4,6,5,4],[7,5,1,6,5,4,5,10,6,5,4]],"apices":[0,2]},{"L":11,"a":0,"b":4,"starts":[4835833,27301969],"tapes":[[3,2,3,1,8,12,1,5,7,2,1],[9,2,3,1,2,12,1,5,7,2,1]],"apices":[2,4]},{"L":11,"a":0,"b":5,"starts":[9083747,20684207],"tapes":[[12,4,2,4,5,1,2,3,4,14,4],[6,4,2,4,5,7,2,3,4,14,4]],"apices":[0,2]},{"L":11,"a":5,"b":10,"starts":[622103,4906943],"tapes":[[3,7,3,2,9,3,1,9,5,1,26],[3,7,3,2,9,9,1,9,5,1,20]],"apices":[11,1]},{"L":11,"a":3,"b":10,"starts":[8239069,11843233],"tapes":[[5,7,2,10,11,6,3,1,6,3,8],[5,7,2,4,11,6,3,1,6,3,14]],"apices":[3,1]},{"L":11,"a":3,"b":7,"starts":[24665161,45419761],"tapes":[[11,3,1,3,6,9,6,20,9,6,6],[11,3,1,15,6,9,6,8,9,6,6]],"apices":[1,3]},{"L":11,"a":4,"b":10,"starts":[21835043,45635699],"tapes":[[9,1,12,5,6,1,3,11,4,3,15],[9,1,12,5,18,1,3,11,4,3,3]],"apices":[0,2]},{"L":10,"a":4,"b":9,"starts":[622109,4906949],"tapes":[[7,3,2,9,3,1,9,5,1,26],[7,3,2,9,9,1,9,5,1,20]],"apices":[11,1]},{"L":10,"a":0,"b":5,"starts":[296183,329951],"tapes":[[9,6,4,8,3,3,1,9,2,3],[3,6,4,8,3,9,1,9,2,3]],"apices":[0,2]},{"L":11,"a":6,"b":10,"starts":[13714777,68365417],"tapes":[[2,6,12,1,2,3,7,5,3,1,5],[2,6,12,1,2,3,1,5,3,1,11]],"apices":[2,4]}]
```

The search used a sieve through 60 million, matching the unchanged gaps, sum of the two changed gaps, changed gap mod6 and first prime mod12; the two additional L=10 cases were found through 20 million. Hashes retrieve candidates only; the proof uses literal trial division and complete read disagreement checks.

## 3. Replay

```js
let W=[{"L":8,"a":0,"b":4,"starts":[128767,206923],"tapes":[[23,3,6,1,2,10,2,6],[5,3,6,1,20,10,2,6]],"apices":[7,1]},{"L":8,"a":3,"b":7,"starts":[48481,137353],"tapes":[[3,2,3,13,2,3,3,1],[3,2,3,7,2,3,3,7]],"apices":[6,0]},{"L":9,"a":0,"b":4,"starts":[289169,513977],"tapes":[[1,5,4,2,10,14,1,3,2],[7,5,4,2,4,14,1,3,2]],"apices":[5,1]},{"L":9,"a":0,"b":5,"starts":[476009,663581],"tapes":[[7,2,1,5,1,9,11,3,1],[1,2,1,5,1,15,11,3,1]],"apices":[0,2]},{"L":9,"a":3,"b":8,"starts":[995329,2019001],"tapes":[[5,1,3,8,3,4,2,3,6],[5,1,3,2,3,4,2,3,12]],"apices":[1,5]},{"L":9,"a":4,"b":8,"starts":[234961,1855741],"tapes":[[3,5,1,5,7,2,1,2,15],[3,5,1,5,19,2,1,2,3]],"apices":[2,8]},{"L":10,"a":0,"b":6,"starts":[2918477,5428637],"tapes":[[1,6,5,3,6,1,8,12,1,2],[7,6,5,3,6,1,2,12,1,2]],"apices":[0,2]},{"L":10,"a":0,"b":4,"starts":[230221,577849],"tapes":[[3,3,3,9,8,4,5,6,3,1],[9,3,3,9,2,4,5,6,3,1]],"apices":[2,0]},{"L":10,"a":5,"b":9,"starts":[464749,2362729],"tapes":[[2,7,2,1,2,12,1,3,2,3],[2,7,2,1,2,6,1,3,2,9]],"apices":[4,2]},{"L":10,"a":3,"b":9,"starts":[786881,9412973],"tapes":[[3,1,6,15,3,2,4,5,6,4],[3,1,6,9,3,2,4,5,6,10]],"apices":[4,0]},{"L":11,"a":0,"b":6,"starts":[9462457,15671749],"tapes":[[8,7,12,3,2,9,16,3,5,6,1],[2,7,12,3,2,9,22,3,5,6,1]],"apices":[0,2]},{"L":11,"a":0,"b":7,"starts":[1704893,42173333],"tapes":[[13,5,1,6,5,4,5,4,6,5,4],[7,5,1,6,5,4,5,10,6,5,4]],"apices":[0,2]},{"L":11,"a":0,"b":4,"starts":[4835833,27301969],"tapes":[[3,2,3,1,8,12,1,5,7,2,1],[9,2,3,1,2,12,1,5,7,2,1]],"apices":[2,4]},{"L":11,"a":0,"b":5,"starts":[9083747,20684207],"tapes":[[12,4,2,4,5,1,2,3,4,14,4],[6,4,2,4,5,7,2,3,4,14,4]],"apices":[0,2]},{"L":11,"a":5,"b":10,"starts":[622103,4906943],"tapes":[[3,7,3,2,9,3,1,9,5,1,26],[3,7,3,2,9,9,1,9,5,1,20]],"apices":[11,1]},{"L":11,"a":3,"b":10,"starts":[8239069,11843233],"tapes":[[5,7,2,10,11,6,3,1,6,3,8],[5,7,2,4,11,6,3,1,6,3,14]],"apices":[3,1]},{"L":11,"a":3,"b":7,"starts":[24665161,45419761],"tapes":[[11,3,1,3,6,9,6,20,9,6,6],[11,3,1,15,6,9,6,8,9,6,6]],"apices":[1,3]},{"L":11,"a":4,"b":10,"starts":[21835043,45635699],"tapes":[[9,1,12,5,6,1,3,11,4,3,15],[9,1,12,5,18,1,3,11,4,3,3]],"apices":[0,2]},{"L":10,"a":4,"b":9,"starts":[622109,4906949],"tapes":[[7,3,2,9,3,1,9,5,1,26],[7,3,2,9,9,1,9,5,1,20]],"apices":[11,1]},{"L":10,"a":0,"b":5,"starts":[296183,329951],"tapes":[[9,6,4,8,3,3,1,9,2,3],[3,6,4,8,3,9,1,9,2,3]],"apices":[0,2]},{"L":11,"a":6,"b":10,"starts":[13714777,68365417],"tapes":[[2,6,12,1,2,3,7,5,3,1,5],[2,6,12,1,2,3,1,5,3,1,11]],"apices":[2,4]}];
let known=new Set,checked=0;
function prime(x){if(x<2)return false;for(let d=2;d*d<=x;d++)if(x%d===0)return false;return true}
function apex(g){while(g.length>1)g=g.slice(1).map((v,i)=>Math.abs(v-g[i]));return g[0]}
for(let w of W){let {L,a,b}=w;let P=w.tapes.map((g,i)=>{let p=[w.starts[i]];for(let v of g)p.push(p.at(-1)+2*v);return p});
 for(let p of P)for(let k=p[0];k<=p.at(-1);k++){if(prime(k)!==p.includes(k))throw Error("adjacency");checked++}
 if(P[0].some((x,i)=>x%12!==P[1][i]%12)||w.apices.some((x,i)=>x!==apex(w.tapes[i]))||w.apices[0]===w.apices[1])throw Error("metadata");
 for(let u=0;u<=L;u++)for(let v=u+1;v<=L;v++)if((P[0][v]-P[0][u]!==P[1][v]-P[1][u])!==((u>a&&u<=b)!==(v>a&&v<=b)))throw Error("cut");
 let m=0;for(let i=a+1;i<=b;i++)m|=1<<i;known.add(L+":"+m);
}
if(checked!==4390)throw Error("positions");
let reference=[{"L":5,"a":[1,3,4,1]},{"L":6,"a":[1,2,5,8,1]},{"L":7,"a":[1,8,7,66,16,1]},{"L":8,"a":[1,2,14,48,123,32,1]},{"L":9,"a":[1,13,37,543,492,3016,64,1]},{"L":10,"a":[1,2,88,412,1790,6848,5790,128,1]},{"L":11,"a":[1,18,188,11532,7951,244839,120686,209145,256,1]}];
for(let {L,a} of reference)for(let d=3;d<L;d++){
 let all=[];for(let u=0;u<=L;u++)for(let v=u+1;v<=Math.min(L,u+d-1);v++)all.push([u%L,v%L]);
 let target=Math.ceil(d*L/2),deg=new Int8Array(L),rem=new Int8Array(L),B=[];
 for(let [u,v] of all){rem[u]++;rem[v]++}
 let ct=0,bad=0,odd=L*d%2,cap=d+odd;
 function go(i,n,exc){
 if(n>target||n+all.length-i<target||exc>odd)return;for(let v=0;v<L;v++)if(deg[v]+rem[v]<d||deg[v]>cap)return;
 if(i===all.length){
  if(d<5){let fail=false;for(let m=2;m<1<<L;m+=2){let k=0;for(let [u,v] of B){k+=((m>>u)^(m>>v))&1;if(k>=d)break;}
   if(k<d){if(!known.has(L+":"+m))throw Error("missing hostile");fail=true;}}
   if(fail){bad++;return;}}
  ct++;return;
 }
 let[u,v]=all[i];rem[u]--;rem[v]--;go(i+1,n,exc);let add=(deg[u]===d)+(deg[v]===d);deg[u]++;deg[v]++;B.push([u,v]);go(i+1,n+1,exc+add);B.pop();deg[u]--;deg[v]--;rem[u]++;rem[v]++;
 }
 go(0,0,0);if(ct!==a[d-2])throw Error("count");
 console.log({L,d,ct,bad});
}
```

At high d this enumeration uses the proved density theorem; at d=3,4 it checks every quotient cut and verifies that every rejected bank is opposed by a literal witness. Banks violating a singleton degree are excluded by Fermat's literal certificates, not by a conjecture about prime density. At d=2 the optimal width-one cycle is unique; at d=L all non-span physical intervals are mandatory. Thus the table counts actual-prime apex-only optimal banks at the sharp resource pair, not just the subset that reconstructs every tape.

## Three archive transfers

- [March S200 perpendicular embedding and wiring fibers](https://github.com/eliottcassidy2000/math/commit/4a2f81d60a79bbd234e85e848f2dfb07f0dacf80): the two endpoint choices can share the same quotient graph, just as a marked wiring choice can vary without changing the inner class. At d=L−1 this becomes exactly 2^(L−3) physical representatives of one complete graph.
- [July S93 radius-derivative loneliness profile](https://github.com/eliottcassidy2000/math/commit/bd1bf99174405584b3514cde5b5e1d23e35d5692): a slope alone can miss distinctions within a tight locus. Here size and width are the tight locus, and enumerating distinct optimal physical banks supplies its finer invariant.
- [July S11 pinned-only witness correction](https://github.com/eliottcassidy2000/math/commit/6cb977e89b8fb3e4021a7c224b39b9179ccb4703): CRT-free coordinates may destroy purported universal tests, so a finite profile witness must be pinned. Here actual opposing-apex windows, not just a geometric cut, rule out the residual bad banks.

This proves an observer combinatorics classification on 5–11 actual consecutive gaps. It gives no proof of the infinite leading wall and does not certify the trusted span from coarser observations.
