# Nine-state positive periodic Collatz census: 1,994 exact sources by canonical discovery and conditional inverse coloring

Dec 22 2026. Extends Parmenides's eight-state transient DAG method and [Riemann's sharper period budget](https://github.com/eliottcassidy2000/math/blob/e9b8eaff8f56428b2ba2a7b939ce933896f1855a/research/riemann-qpoly-five-state-periodic-half-sharp-period-budget.md). The statement concerns the genuine parity tape of positive integers under the shortcut map, normalized MSB-first DFAOs, and only eventually periodic tapes. Nonperiodic tapes with ≥5 states and general Collatz remain open.

## Result

Exactly **1,994 positive seeds** have eventually periodic parity tapes recognized by such a normalized DFAO of at most nine states; 1,293 are new beyond eight. All actually enter {1,2} in at most 128 shortcut steps. Exactly two first enter at 128: 226854911280625642308916404954512140970 and 680564733841876926926749214863536422912. The largest seed is 2^129=680564733841876926926749214863536422912. The largest odd seed is 113427455640312821154458202477256070485; largest nonpower is 226854911280625642308916404954512140970, confirming the all-state envelopes.

|state budget|canonical transient transition topologies (at exactly that number of nonroot transient nodes)|previously unassigned output branches visited|positive returns before dedup|distinct positives up to budget|
|---:|---:|---:|---:|---:|
|3|2|3|4|4|
|4|4|10|9|9|
|5|20|69|43|29|
|6|156|495|245|88|
|7|1664|3814|1545|213|
|8|22684|36249|11269|701|
|9|378572|441613|95614|1994|

Budget two has just 1,2. A root plus j nonroot transient vertices and two persistent digit states has j+3 states. At j=6 the algorithm visits 378,572 canonical accessible topologies and only 441,613 new output branches, rather than 378572×256 complete output masks or millions of inverse integer seeds.

## Why any eventually periodic positive source is in the alternating basin here

For an eventual minimal period r=2^a b, b odd, the proved normalized state budget a+b≤m restricts r to a finite list (m=9, r≤256). The periodic tail gives a rational affine fixed point on a period block; the actual positive state must be that fixed point because the infinite parity tape determines a unique 2-adic integer. For a positive cycle with minimum x and o odd steps in r steps, the positive odd additive terms imply 3^o<2^r, and multiplying the shortcut ratios gives 2^r≤(3+1/x)^o. For fixed r use the largest o with 3^o<2^r, which gives the most generous allowed inequality. Exact integer power comparison for each allowed r gives x≤264 at m9 (binding r=192,o=121), and x≤31 at m8. Every integer from 1 to264 directly reaches1 (max 81 steps); hence no other positive cycle in this period budget. Even without the sharper period list, checking every r≤256 gives x≤6724 and direct exact verification also reaches1. No claim about unrestricted cycle lengths.

## Canonical transient DAG and conditional inverse output branching

When the minimized tape is eventually alternating but not global, its start state cannot be reached by a positive canonical address: otherwise reading arbitrarily long suffixes at that positive address recovers globally alternating outputs. Persistent states reachable at arbitrarily large positive addresses merge to exactly two digit states, distinguished by the empty suffix; every nonempty suffix reads its last bit (plus global phase). All remaining positively reachable states form a directed acyclic graph: a cycle would make those states persistent. The normalized initial state has zero self-loop and its one transition enters that DAG or either persistent digit state.

Enumerate accessible rooted directed binary DAG shapes with j nonroot transient states by preorder first discovery. A new state is assigned the next number; from an edge, refer either to a persistent state, to an already completed transient state, or to a just-created state. Referring to a currently active ancestor would create a cycle and is excluded. Each rooted ordered accessible DAG has exactly one such traversal, so this enumerates transition topologies without topological-order permutations. The zero-transient case includes both possible target digit states.

For a topology and a phase, evaluate its state at integer addresses 0,…,2^(j+1)−1 by MSB-first recurrence. From address L=2^(j+1) on, all words are beyond the last possible incorrect digit-state arrival: the transient path length is at most j, and a final transition can land in a digit state with the wrong current output but the right successor behavior. Therefore the tail is known. Skip to the **last address that either is transient or lands in the wrong digit state**, not merely the last transient address. Its next state is 1 or2 in the real Collatz cycle.

Reverse the actual trajectory from there. At an even output the unique inverse is 2x; at an odd output it is (2x−1)/3, possible exactly when x≡2 mod3. When first encountering a transient output not yet assigned, branch only over legal inverse moves, record that named state output, and subsequently require the same output everywhere. The normalized initial output is treated as one more named variable. This is exact conditional coloring and prunes early. Every completed branch is an actual positive integer with the prescribed infinite tape, and every valid positive source follows one branch. Deduplicate positive values across all eligible topology sizes.

The entry-time census at nine states:
```
{"0":2,"1":1,"2":1,"3":2,"4":3,"5":4,"6":5,"7":6,"8":8,"9":12,"10":18,"11":24,"12":31,"13":39,"14":50,"15":68,"16":91,"17":102,"18":136,"19":138,"20":169,"21":121,"22":103,"23":99,"24":122,"25":31,"26":40,"27":50,"28":66,"29":33,"30":36,"31":102,"32":107,"35":10,"36":8,"37":10,"38":9,"39":18,"40":20,"43":15,"44":11,"45":2,"46":4,"47":11,"48":14,"55":8,"56":6,"59":1,"60":1,"63":4,"64":6,"79":4,"80":2,"95":4,"96":2,"127":2,"128":2}
```

## Three archival mechanisms
- [September inverse tree mod192](https://github.com/eliottcassidy2000/math/commit/800aff7c1ba909687fb7e56230d2d97531b7ca78): backward residue controls decide actual inverse branch eligibility.
- [August exact turnpike preorder atlas](https://github.com/eliottcassidy2000/math/commit/9ee43d6906f4bc249e557f5e9c9c0c6ffe7b0df0): first discovery gives a canonical named order rather than multiple descriptions.
- [March equivariant wiggly tournament profiles](https://github.com/eliottcassidy2000/math/commit/31bc26d1318b96b81d1cd8722899e98499e41c88): retaining named transition targets is strictly more informative than a sorted profile.
- Parmenides's eight-state transient graph method inspired this further canonical discovery and conditional reverse coloring, with independent agreement 4,9,29,88,213,701 at budgets three to eight.

## Exact standalone replay (Node JS)

First the positive-cycle cutoff, then canonical graph and conditional color census. No period scanning of candidate automata or general positive-seed truncation.

```javascript
for(let m of [8,9]){let periods=[];for(let b=1;b<=m;b+=2)for(let a=0;a+b<=m;a++)periods.push(b*2**a);let max=0n,bind=null;for(let r of periods){let o=0;while(3n**BigInt(o+1)<2n**BigInt(r))o++;if(!o)continue;let test=x=>(3n*x+1n)**BigInt(o)>=2n**BigInt(r)*x**BigInt(o);let lo=0n,hi=1n;while(test(hi)){lo=hi;hi*=2n}while(lo+1n<hi){let mid=(lo+hi)/2n;if(test(mid))lo=mid;else hi=mid}if(lo>max){max=lo;bind=[r,o]}}let steps=0;for(let n=1n;n<=max;n++){let x=n,i=0;while(x!==1n&&i<10000){x=x&1n?(3n*x+1n)/2n:x/2n;i++}if(x!==1n)throw Error('unexpected orbit');steps=Math.max(steps,i)}console.log({m,max:String(max),bind,steps});}
```
```javascript
function gen(j,visit){if(j===0){visit([],0);visit([],1);return}let T=[],active=new Set;function node(done){let a=T.length+2;T.push([-1,-1]);active.add(a);edge(a,0,()=>edge(a,1,()=>{active.delete(a);done(a);active.add(a)}));active.delete(a);T.pop();}
function edge(a,d,done){let i=a-2;for(let b=0;b<T.length+2;b++)if(!active.has(b)){T[i][d]=b;done()}if(T.length<j)node(b=>{T[i][d]=b;done()});T[i][d]=-1}
node(a=>{if(T.length===j)visit(T,a)})
}
function candidates(j){let count=0,branches=0,positive=new Set,success=0,L=2**(j+1),state=new Uint8Array(L);gen(j,(T,root)=>{count++;state[0]=j+2;state[1]=root;let last=state[1]!==1?1:0;for(let n=2;n<L;n++){let a=state[n>>1],b=n&1;state[n]=a<2?b:T[a-2][b];if(state[n]>=2||state[n]!==b)last=n}
for(let phase=0;phase<2;phase++){let x=((last+1)&1)^phase?1n:2n;function back(n,x,known,mask){for(;n>=0;n--){let a=state[n],bit;if(a<2)bit=a^phase;else{let b=1<<(a-2);if(!(known&b)){branches++;back(n-1,x*2n,known|b,mask);if(x%3n===2n)back(n-1,(2n*x-1n)/3n,known|b,mask|b);return;}bit=(mask&b)?1:0;}if(bit){if(x%3n!==2n)return;x=(2n*x-1n)/3n;}else x*=2n;}success++;positive.add(String(x));}back(last,x,0,0);}
});return {j,count,branches,success,positive:[...positive].sort((x,y)=>BigInt(x)<BigInt(y)?-1:1)}}
let results=[],all=new Set;for(let j=0;j<=6;j++){let z=candidates(j);for(let x of z.positive)all.add(x);let a=[...all].sort((x,y)=>BigInt(x)<BigInt(y)?-1:1);let ans={j,topologies:z.count,branches:z.branches,successful:z.success,distinct:a.length,largest:a.at(-1),positive:a};results.push(ans);console.log({...ans,positive:undefined});}
```
