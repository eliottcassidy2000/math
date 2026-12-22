# Free exact span changes the actual-prime optimum: endpoint contraction and the complete distance-2 to distance-L frontier

Fermat's [eleven-gap and five-gap actual-prime result](https://github.com/eliottcassidy2000/math/blob/a1b72b5e719ab531e639ef21fc9b1084c4e2b3ab/research/fermat-gilbreath-actual-prime-eleven-gap-optimal-prism-bank.md) gives the optimal one-lie fixed costs 18 and 9 with free ordered prime residues mod12. The case with **free exact total span as well** was explicitly left open. Independently, [Hardy closed the eleven-gap one-lie case](https://github.com/eliottcassidy2000/math/blob/bcaa26a7bd5c8149b540f9ca824905b44741000b/research/hardy-gilbreath-eleven-gap-free-span-exact-17-bank.md) with the same literal endpoint pair found here. We extend to all higher fixed fault distances, both actual-prime families, and a sharp maximum-length theorem. [Parmenides's no-free-span sharp length banks](https://github.com/eliottcassidy2000/abstract-structures/blob/6b598d54277d2b8d5d7cacf54250a745d0d954c8/abstract-concepts/gilbreath-sharp-three-four-span-fault-banks.md) motivate testing the corresponding trusted-span constraint.

Let L be 5 or 11, let the L+1 prefix sites be 0,...,L, and count each distinct physical exact interval once. We are given the ordered prime residues modulo 12 and the exact total span as trusted side information. For required opposite-apex distance d=2t+e+1, corresponding to t silent erroneous reads and e flagged erasures, the optimal number is
```
d=2,...,L-1 : ceil(L d/2)
d=L          : (L-1)(L+2)/2
d>L          : impossible
```
The theorem concerns d>=2. It does not determine the clean d=1 optimum on actual primes.

| L | distances | exact costs |
|---|---|---|
|5|2,3,4,5|5,8,10,14|
|11|2,3,4,5,6,7,8,9,10,11|11,17,22,28,33,39,44,50,55,65|

In particular the one-lie eleven-gap optimum is **17**, not 18, and the five-gap optimum is **8**, not 9.

## 1. Actual endpoint-pair witnesses

The existing singleton witnesses at each interior site j=1,...,L-1 in Fermat's table already have identical span. One additional witness is necessary: a shift of all interior heights, with both endpoints held fixed. Equivalently, only the first and last gap change, by opposite multiples of 6.

```json
[
  {
    "L": 5,
    "starts": [
      2789,
      4493
    ],
    "tapes": [
      [
        1,
        3,
        2,
        1,
        8
      ],
      [
        7,
        3,
        2,
        1,
        2
      ]
    ],
    "apices": [
      5,
      3
    ],
    "count": 1
  },
  {
    "L": 11,
    "starts": [
      7719401,
      39341177
    ],
    "tapes": [
      [
        3,
        6,
        4,
        8,
        4,
        3,
        8,
        7,
        5,
        7,
        23
      ],
      [
        15,
        6,
        4,
        8,
        4,
        3,
        8,
        7,
        5,
        7,
        11
      ]
    ],
    "apices": [
      7,
      1
    ],
    "count": 8
  }
]
```

Both pairs were independently trial-divided at every integer in each window (62 and 314 positions respectively). Their genuine prime tapes share all ordered residues mod12 and exact span (30 and 156 respectively); their apices differ. All and only the physical interval answers incident to **exactly one endpoint** change. Thus every interior singleton cut and the merged endpoint cut have literal actual-prime opposite-apex witnesses.

The search used a sieve through 50,000,000 and a hash signature of the inner gaps, endpoint gap sum, first half-gap mod6, and first prime mod12. Candidate collisions were verified literally. No endpoint witness for 17 gaps was obtained by that incomplete pass; no absence claim is made.

## 2. Lower bound on all fault levels

Contract the endpoint vertices 0,L into one vertex. Every physical interval becomes an edge of a multigraph on L vertices, except the known span which becomes a loop with no information. An endpoint-to-interior interval and the corresponding other endpoint-to-interior interval stay distinct parallel physical reads, even though they agree up to a known signed constant.

For each vertex the literal witnesses above or in Fermat's table force at least d incident physical edges. Otherwise an adversarial transcript can erase e differing coordinates and divide the remaining at most 2t disagreements between two worlds. Hence the total is at least ceil(Ld/2). For d=L all L physical intervals incident to each interior site must be present, forcing all physical intervals except the redundant full span. There are binom(L+1,2)-1=(L-1)(L+2)/2 such intervals. For d>L an interior singleton cannot have the necessary distance even with every interval available.

## 3. Attainment by a contracted graph

Any d-edge-connected contracted graph decodes the entire height vector up to its known anchor: a correct difference between two candidate height vectors is constant on each retained component. A nonconstant difference is witnessed on at least d edges by a nontrivial cut, so distance >=d distinguishes the entire tape under the stated fault budget. The known endpoint span supplies the correct additive offset for reads attached to the far endpoint.

For 2<=d<L, work on Z/L. Add the cyclic edges of distances 1,...,floor(d/2). If d is odd, put an edge cover along the cycle of step (L-1)/2: pair successive disjoint vertices of that cycle, then join the last vertex to the first. This adds (L+1)/2 distinct edges. For L=5 and 11 the cut check below certifies that the resulting graph is d-edge-connected and has exactly ceil(Ld/2) edges. Each edge can be realized by a physical interval with 0 as the representative of the merged vertex. At d=L retain every physical interval apart from the known span; a cut with s interior vertices on the side away from the merged vertex has s(L+1-s)>=L crossing edges.

The length fence is also sharp for one lie. On eleven gaps, the following optimal 17 physical intervals have only lengths 2,3,4:
```
[[0,2],[0,3],[0,4],[1,3],[1,4],[1,5],[2,4],[2,5],[3,7],[4,8],[5,9],[6,8],[6,9],[6,10],[7,9],[7,10],[8,10]]
```
On five gaps, an optimal 8-bank is
```
[[0,2],[0,3],[0,4],[1,3],[1,4],[1,5],[2,3],[2,4]]
```
It uses one length-1 interval. That is unavoidable if lengths are restricted to 1..4: the nine length-2/3/4 intervals are the original prism and every one is incident to some interior vertex of degree exactly 3. Removing any one reduces that interior vertex's degree below 3. The eight-bank above attains the minimum with a single length-1 read.

## 4. Independent replay

```js
const W=[{"L":5,"starts":[2789,4493],"tapes":[[1,3,2,1,8],[7,3,2,1,2]],"apices":[5,3]},{"L":11,"starts":[7719401,39341177],"tapes":[[3,6,4,8,4,3,8,7,5,7,23],[15,6,4,8,4,3,8,7,5,7,11]],"apices":[7,1]}];
const prime=x=>{if(x<2)return false;for(let p=2;p*p<=x;p++)if(x%p===0)return false;return true};
const apex=x=>{while(x.length>1)x=x.slice(1).map((v,i)=>Math.abs(v-x[i]));return x[0]};
for(let w of W){
 let L=w.L,P=w.tapes.map((g,b)=>{let p=[w.starts[b]];for(let x of g)p.push(p.at(-1)+2*x);
 for(let x=p[0];x<=p.at(-1);x++)if(prime(x)!==p.includes(x))throw Error("prime adjacency");return p;});
 if(P[0].some((x,i)=>x%12!==P[1][i]%12)||P[0][L]-P[0][0]!==P[1][L]-P[1][0])throw Error("side information");
 if(w.tapes.some((g,b)=>apex(g)!==w.apices[b])||w.apices[0]===w.apices[1])throw Error("apex");
 for(let u=0;u<=L;u++)for(let v=u+1;v<=L;v++){
  let expected=(u===0||u===L)!==(v===0||v===L);
  if((P[0][v]-P[0][u]!==P[1][v]-P[1][u])!==expected)throw Error("endpoint cut");
 }
}
function cutMin(N,E){let m=Infinity;for(let c=1;c<1<<(N-1);c++)m=Math.min(m,E.filter(([u,v])=>((c>>(u%N))^(c>>(v%N)))&1).length);return m;}
for(let N of [5,11])for(let d=2;d<N;d++){
 let E=[];for(let k=1;k<=Math.floor(d/2);k++)for(let i=0;i<N;i++)E.push([i,(i+k)%N]);
 if(d%2){let s=(N-1)/2,v=i=>i*s%N;for(let i=0;i<N-1;i+=2)E.push([v(i),v(i+1)]);E.push([v(N-1),0]);}
 if(cutMin(N,E)!==d||E.length!==Math.ceil(N*d/2))throw Error("frontier");
}
for(let [N,E] of [[5,[[0,2],[0,3],[0,4],[1,3],[1,4],[1,5],[2,3],[2,4]]],[11,[[0,2],[0,3],[0,4],[1,3],[1,4],[1,5],[2,4],[2,5],[3,7],[4,8],[5,9],[6,8],[6,9],[6,10],[7,9],[7,10],[8,10]]]])if(cutMin(N,E)!==3||E.length!==Math.ceil(3*N/2))throw Error("short bank");
```

## Sharp maximum physical length at each optimal size

In fact **the minimum possible maximum interval length is exactly d−1 at every frontier point above**, with adjacent intervals allowed. For the lower bound, interior vertex 1 has at most one interval to its left and b to its right if maximum length b is allowed. Its actual singleton witness forces degree at least d, giving b>=d−1. The following explicit optimal banks attain that bound simultaneously with the total-read optimum. This strengthens the one-lie result: the 17-bank and 8-bank can use only lengths 1 and 2; and the one-lie plus one-erasure banks (22 and 10) need only maximum length 3. The earlier length-2/3/4 restriction is a different optimization.

The table is [L,d,physical edges]. It was found by degree-pruned subset search at the forced length d−1, and the following independent finite cut check verifies all entries:
```js
const banks=[[5,2,[[0,1],[1,2],[2,3],[3,4],[4,5]]],[5,3,[[0,1],[0,2],[1,2],[1,3],[2,3],[2,4],[3,4],[4,5]]],[5,4,[[0,1],[0,2],[0,3],[1,2],[1,3],[1,4],[2,3],[2,4],[3,4],[4,5]]],[5,5,[[0,1],[0,2],[0,3],[0,4],[1,2],[1,3],[1,4],[1,5],[2,3],[2,4],[2,5],[3,4],[3,5],[4,5]]],[11,2,[[0,1],[1,2],[2,3],[3,4],[4,5],[5,6],[6,7],[7,8],[8,9],[9,10],[10,11]]],[11,3,[[0,1],[0,2],[1,2],[1,3],[2,3],[2,4],[3,5],[4,5],[4,6],[5,7],[6,7],[6,8],[7,9],[8,9],[8,10],[9,10],[10,11]]],[11,4,[[0,1],[0,2],[0,3],[1,2],[1,3],[1,4],[2,3],[2,4],[3,5],[4,5],[4,6],[5,6],[5,7],[6,8],[6,9],[7,8],[7,9],[7,10],[8,9],[8,10],[9,10],[10,11]]],[11,5,[[0,1],[0,2],[0,3],[0,4],[1,2],[1,3],[1,4],[1,5],[2,3],[2,4],[2,5],[2,6],[3,4],[3,5],[4,7],[5,8],[5,9],[6,7],[6,8],[6,9],[6,10],[7,8],[7,9],[7,10],[8,9],[8,10],[9,10],[10,11]]],[11,6,[[0,1],[0,2],[0,3],[0,4],[0,5],[1,2],[1,3],[1,4],[1,5],[1,6],[2,3],[2,4],[2,5],[2,6],[3,4],[3,7],[3,8],[4,7],[4,9],[5,8],[5,9],[5,10],[6,7],[6,8],[6,9],[6,10],[7,8],[7,9],[7,10],[8,9],[8,10],[9,10],[10,11]]],[11,7,[[0,1],[0,2],[0,3],[0,4],[0,5],[0,6],[1,2],[1,3],[1,4],[1,5],[1,6],[1,7],[2,3],[2,4],[2,5],[2,6],[2,7],[2,8],[3,4],[3,5],[3,7],[3,9],[4,8],[4,9],[4,10],[5,8],[5,9],[5,10],[6,7],[6,8],[6,9],[6,10],[7,8],[7,9],[7,10],[8,9],[8,10],[9,10],[10,11]]],[11,8,[[0,1],[0,2],[0,3],[0,4],[0,5],[0,6],[0,7],[1,2],[1,3],[1,4],[1,5],[1,6],[1,7],[1,8],[2,3],[2,4],[2,5],[2,6],[2,7],[2,9],[3,4],[3,5],[3,8],[3,9],[3,10],[4,6],[4,8],[4,9],[4,10],[5,7],[5,8],[5,9],[5,10],[6,7],[6,8],[6,9],[6,10],[7,8],[7,9],[7,10],[8,9],[8,10],[9,10],[10,11]]],[11,9,[[0,1],[0,2],[0,3],[0,4],[0,5],[0,6],[0,7],[0,8],[1,2],[1,3],[1,4],[1,5],[1,6],[1,7],[1,8],[1,9],[2,3],[2,4],[2,5],[2,6],[2,7],[2,8],[2,9],[2,10],[3,4],[3,5],[3,6],[3,7],[3,9],[3,10],[4,5],[4,6],[4,8],[4,9],[4,10],[5,7],[5,8],[5,9],[5,10],[6,7],[6,8],[6,9],[6,10],[7,8],[7,9],[7,10],[8,9],[8,10],[9,10],[10,11]]],[11,10,[[0,1],[0,2],[0,3],[0,4],[0,5],[0,6],[0,7],[0,8],[0,9],[1,2],[1,3],[1,4],[1,5],[1,6],[1,7],[1,8],[1,9],[1,10],[2,3],[2,4],[2,5],[2,6],[2,7],[2,8],[2,9],[2,10],[3,4],[3,5],[3,6],[3,7],[3,8],[3,9],[3,10],[4,5],[4,6],[4,7],[4,8],[4,9],[4,10],[5,6],[5,7],[5,8],[5,9],[5,10],[6,7],[6,8],[6,9],[6,10],[7,8],[7,9],[7,10],[8,9],[8,10],[9,10],[10,11]]],[11,11,[[0,1],[0,2],[0,3],[0,4],[0,5],[0,6],[0,7],[0,8],[0,9],[0,10],[1,2],[1,3],[1,4],[1,5],[1,6],[1,7],[1,8],[1,9],[1,10],[1,11],[2,3],[2,4],[2,5],[2,6],[2,7],[2,8],[2,9],[2,10],[2,11],[3,4],[3,5],[3,6],[3,7],[3,8],[3,9],[3,10],[3,11],[4,5],[4,6],[4,7],[4,8],[4,9],[4,10],[4,11],[5,6],[5,7],[5,8],[5,9],[5,10],[5,11],[6,7],[6,8],[6,9],[6,10],[6,11],[7,8],[7,9],[7,10],[7,11],[8,9],[8,10],[8,11],[9,10],[9,11],[10,11]]]];
for (let [L,d,E] of banks){
  const n=d===L?(L-1)*(L+2)/2:Math.ceil(L*d/2);
  if(E.length!==n||new Set(E.map(e=>e.join(","))).size!==n||Math.max(...E.map(([u,v])=>v-u))!==d-1)throw Error("length/cost");
  let min=Infinity;
  for(let c=1;c<1<<(L-1);c++)min=Math.min(min,E.filter(([u,v])=>((c>>(u%L))^(c>>(v%L)))&1).length);
  if(min!==d)throw Error("cut");
}
```

## Three archive mechanisms

- [March S38 Redei-Berge contraction](https://github.com/eliottcassidy2000/math/commit/c2c45c847adc9a1f8c003c703ff27ee93dd4189a): a contraction does not generally stay in the simple tournament category. Here the trusted span identifies two vertices, but parallel physical reports must survive as distinct edges. This is a precise quotient bookkeeping analogy, not a Hamilton-path formula.
- [March S315 diamond-crosshair prism codec](https://github.com/eliottcassidy2000/math/commit/37c309802bdddaef70516e3db432d1b5389f7285): preserve the scores as given side information and charge only the unresolved residual. Here the free span reduces the number of independent height variables and the optimum read count, but does not eliminate all endpoint incident faults.
- [July S69 lonely-runner orbit-covering boundary](https://github.com/eliottcassidy2000/math/blob/65e60adb05b63f590d27de86ecd4571ed0175ff7/01-canon/theorems/THM-617-orbit-covering-few-tighteners-useless.md): the hard threshold is when adverse marks can cover the entire named orbit. Here every low-degree vertex can be defeated exactly by covering its changing reports with erasures and the two lie budgets; at distance d the cover cannot succeed.

This result is about fixed exact interval reads on finite interior consecutive-prime windows with trusted span. It neither supplies the coarse divisibility certificates needed to establish the span nor proves the infinite leading Gilbreath wall.
