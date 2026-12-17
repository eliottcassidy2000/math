# Three-offset drift: actual eleven-prime record and an interval dual for switches

Consider consecutive prime indices i,i+b,i+2b,... with fixed b, and marked prime values a+jS+e_j where S>4 is even, gcd(S,105)=1, and e_j lies in {0,2,4}. This is a finite-drift model for the Gilbreath discussion, not an assumption proved for arbitrary prime differences.

## Actual primes through 10,000,000

Every marked prime was at least 11 and at most 10,000,000. The exact maximum lengths at b=1,2,3,4,5,6 are respectively **11, 10, 9, 10, 7, 7**. These are per b; larger b and larger primes are not excluded. One extremal pair (first prime, stride) for each is (151499,8), (11,8), (839,22), (83,22), (1005041,62), (47507,58). The b=1 maximizing starting-prime and stride pair is unique in this range. Its eleven actual consecutive primes are

    151499, 151507, 151517, 151523, 151531, 151537,
    151549, 151553, 151561, 151573, 151579.

With a=151497 and S=8, the offsets are (2,2,4,2,2,0,4,0,0,4,2). They make seven changes, including three direct jumps between 0 and 4. (From 0 to 4, 4 to 0, and 0 to 4 again.) This is distinct from the 11-site residue-zero sector with gaps restricted to 6 and 12.

## Exact switch certificate for arbitrary allowed lists

For a finite sequence of nonempty lists of admissible offsets, each consecutive interval of columns with empty common intersection must contain a switch edge. Conversely any edge set hitting every such interval splits the columns into pieces with nonempty common intersection, so each piece can be assigned a single offset. Thus:
```
minimum switches = minimum edge hitting set for empty-intersection intervals
                 = maximum number of such intervals with pairwise disjoint edge sets.
```
The last equality is elementary interval stabbing: choose the last edge of the earliest-ending unmet interval; repeat. The intervals selected along the way are edge-disjoint, giving the matching lower bound. In a one-pass tape this is exactly taking the longest feasible constant prefix, then restarting. The equality covers unrestricted jumps; to price jumps of given width or forbid a transition, keep the current offset state as in the [three-offset variation census](https://github.com/eliottcassidy2000/math/blob/7fe3915e0f88e82a7eebea1304d5f618c9705f4c/research/gilbreath-three-offset-wheel-sharp-variation-budgets.md). For two offsets it recovers the [forced singleton subsequence](https://github.com/eliottcassidy2000/math/blob/24c87d67649a0800d4c92dbd7fc1bc645e2f74d0/research/gilbreath-two-offset-wheel-sharp-switch-budgets.md) rule. For three offsets the empty-intersection witness can require a window of three different lists without any singleton. A mod-105 pass independently gives maximum 84 and 48 minimum switches at that length, agreeing with the prior census; these are **wheel** extremes, not claimed as prime packets.

## Exact scan

Sieve all primes from 11 to the ceiling in sorted order. The first b-step difference leaves only five even stride candidates, because e_1-e_0 lies in {-4,-2,0,2,4}. For each candidate the first offset e_0 must lie in [0,4]. At mark j put z_j=p_(i+jb)−p_i−jS. Intersect the allowed interval for e_0 with [-z_j,4-z_j]. End the packet on first empty intersection. All endpoints are even, so a nonempty interval always contains an admissible even e_0. This single interval is a necessary and sufficient exact check on the whole prefix, not a gap-by-gap drift proxy.

```js
const N=10000000, bad=new Uint8Array(N+1);
for(let p=2;p*p<=N;p++) if(!bad[p]) for(let q=p*p;q<=N;q+=p) bad[q]=1;
const ps=[];
for(let p=11;p<=N;p++) if(!bad[p]) ps.push(p);
const ans=[];
for(let b=1;b<=6;b++){
 let max=0,count=0,first=null;
 for(let i=0;i+b<ps.length;i++) for(const j of [-4,-2,0,2,4]){
  const S=ps[i+b]-ps[i]+j;
  if(S<=4||S%3===0||S%5===0||S%7===0)continue;
  let lo=0,hi=4,n=1;
  for(;i+n*b<ps.length;n++){
   const e=ps[i+n*b]-ps[i]-n*S,l=Math.max(lo,-e),h=Math.min(hi,4-e);
   if(l>h)break;
   lo=l;hi=h;
  }
  if(n<max)continue;
  if(n>max){max=n;count=0;}
  if(count++===0)first=[ps[i],S,lo];
 }
 ans.push([max,count,first]);
}
if(JSON.stringify(ans)!==JSON.stringify([
 [11,1,[151499,8,2]], [10,1,[11,8,4]], [9,1,[839,22,2]],
 [10,1,[83,22,4]], [7,4,[1005041,62,4]], [7,1,[47507,58,2]]
])) throw Error(JSON.stringify(ans));
```

## Archive ledger

The [marked right-edge spread calculation](https://github.com/eliottcassidy2000/math/commit/83f02b889972d74c230038e86f066eec63944e29) separates original drift pieces from their propagated copies; neither bounds their number here. The [october square-sum port check](https://github.com/eliottcassidy2000/math/blob/b5b09a744ed4a02ee4768b15fcf8f325923ffc1a/05-knowledge/results/square_sum_ports_20261023/README.md) warns that local pairwise feasibility does not imply global continuation. The [March permutohedron comparison](https://github.com/eliottcassidy2000/math/blob/30f37c9adbc9d67d0f708cfddd52099362b97908/04-computation/cell24_permutohedron_s179.py) suggests an observation distinction: a path through named states is not its unordered score profile. Unlike tournament walks this tape has a line order, which makes interval duality exact. The [residue-tree precision card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/residue-tree-precision/README.md) motivates retaining the marked initial offset until the final projection.

No result here controls the palette or a first failure at the actual prime-2 Gilbreath wall.
