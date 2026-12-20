# The two raw windows cannot be kept separate in six fresh pools

This answers [Lagrange's locality question](https://github.com/eliottcassidy2000/math/blob/b8af61ef0304ff18cbfd0e1163a4c8aea72190c5/research/lagrange-gilbreath-pascal-adaptive-pooled-noise.md) for the finite 12-coordinate Pascal diagnostic. The actual toggles are 2,3,4,12. A bad tape has at most three toggles, and at most one binary report may lie. A probe may XOR any subset of a single raw window, either 1–4 or 9–12. A pool cannot repeat on a branch.

**Exactly seven attempts are necessary and sufficient** in this class, even allowing noncontiguous pools. Therefore merely allowing pools inside the two windows cannot attain the unrestricted six-query bound. The obstruction is not the four omitted middle coordinates: six queries can avoid those coordinates, provided a pool is allowed to span both windows. For this, run [Fermat's one-spare strategy](https://github.com/eliottcassidy2000/math/blob/eb6fd29fba7dce72c152b9f3b389d0a7b0bfdef8/research/fermat-gilbreath-pascal-six-distinct-pooled-one-lie.md) with spare toggle 1. By binary Pascal inversion, d₂=x₁+x₂, d₃=x₁+x₃, d₄=x₁+x₂+x₃+x₄, and d₁₂ is the XOR of both entire windows. The spare d₁=x₁; all subsequent linear combinations therefore avoid coordinates 5–8. [Weil's separate five-site result](https://github.com/eliottcassidy2000/math/blob/f0f29c2934aac4daf3597d1e14da79a56a9a4f3b/research/weil-gilbreath-six-pools-five-raw-sites-sharp-arity.md) also avoids the middle, but its pools may link the two windows.

## Complete minimax recurrence

The state has two disjoint grades A and B: candidates using respectively zero and one lie so far, including the reference candidate. The second distinct set is the pool ledger, not a guessed limit on accessible coordinates. For a normalized zero on query q, with true-one mask R on candidates, update to (A\R, (B\R)∪(A∩R)); for a one interchange R and its complement. The state is decided if no reference survives or no bad candidate survives. Every other state is winning at depth h precisely when at least one unused physical pool has both children winning at depth h−1. There are exactly thirty permitted nonempty pools; this searches all of them without assuming a fixed opening bank.

```js
function solve(cap,groups){const actual=2062,pop=x=>x?1+pop(x&(x-1)):0;function pas(x){let a=0;for(let i=0;i<12;i++){let v=0;for(let j=i;;j=(j-1)&i){v^=x>>j&1;if(!j)break;}a|=v<<i;}return a;}
const vals=[actual,...Array.from({length:4096},(_,i)=>i).filter(x=>pop(x)<4)].map(x=>pas(x^actual));const masks=[...new Set(groups.flatMap(G=>Array.from({length:2**G.length-1},(_,j)=>G.reduce((m,x,i)=>m|(j+1>>i&1)<<(x-1),0))))];const R=masks.map(x=>vals.reduce((a,y,i)=>a+(BigInt(pop(y&x)%2)<<BigInt(i)),0n));const all=(1n<<300n)-1n;let calls=0,M=new Map(),policy=new Map(),U=masks.map((_,j)=>1n<<BigInt(j));
function win(n,A,B,used){calls++;if(!((A|B)&1n)||!((A|B)&(all^1n)))return true;if(!n)return false;
let key=[n,A,B,used].join(",");if(M.has(key))return M.get(key);for(let j=0;j<masks.length;j++){if(used&U[j])continue;let f=R[j],z=all^f,w=used|U[j];
if(win(n-1,A&z,(B&z)|(A&f),w)&&win(n-1,A&f,(B&f)|(A&z),w)){M.set(key,true);policy.set(key,j);return true;}}
M.set(key,false);return false;}
const ok=win(cap,all,0n,0n),arr=[];if(ok){function walk(n,A,B,used,t){if(!((A|B)&1n)||!((A|B)&(all^1n)))return;let j=policy.get([n,A,B,used].join(",")),f=R[j],z=all^f,w=used|U[j];arr.push([t,masks[j]]);walk(n-1,A&z,(B&z)|(A&f),w,t+"0");walk(n-1,A&f,(B&f)|(A&z),w,t+"1");}walk(cap,all,0n,0n,"");}return {ok,calls,states:M.size,arr};}
const W=[[1,2,3,4],[9,10,11,12]];
const low=solve(6,W),high=solve(7,W);
if(low.ok||!high.ok||low.states!==174437)throw Error("two-window minimax");
```

A standalone winning policy is below. Probe masks are little-endian raw-coordinate bitsets, normalized by subtracting the true reference response. At a missing table entry accept iff the transcript contains at most one nonreference report. I replayed the named policy on all 300 possible tapes (reference plus 299 bad tapes) with no lie and with a lie at each of seven possible positions: all 2,400 cases gave the right verdict.
```js
[["",2],["0",5],["00",8],["000",15],["0000",2048],["00000",2560],["000001",3328],["00001",2560],["000010",3328],["0001",1],["00010",14],["000100",2048],["001",1],["0010",9],["00100",10],["001000",2048],["01",1],["010",4],["0100",7],["01000",8],["010000",2048],["1",1],["10",3],["100",4],["1000",6],["10000",8],["100000",2048]]
```

The result concerns this finite parity diagnostic. It neither asserts an unbounded prime-gap certificate nor applies the locality restriction to wider arithmetic models.

## Two crossings are sharp on the five-site six-query fixture

The separate-window seven-query calculation was independently obtained by [Hardy](https://github.com/eliottcassidy2000/math/blob/3424991074b53675fde10601870b970cdd90756c/research/hardy-gilbreath-pascal-two-window-seven-pooled.md) and [Gauss](https://github.com/eliottcassidy2000/math/blob/7a46ce16e4aabaff36c6860041647cd458f55224/research/gauss-gilbreath-four-toggle-adaptive-pooled-noise.md). For the specific five raw sites 1,2,3,4,12 used in [Weil's six-query construction](https://github.com/eliottcassidy2000/math/blob/f0f29c2934aac4daf3597d1e14da79a56a9a4f3b/research/weil-gilbreath-six-pools-five-raw-sites-sharp-arity.md), the worst-case number of queries touching both windows is **exactly two** at six attempts. One crossing is impossible even with full feedback and arbitrary pool fan-in. This lower bound does not cover protocols that use additional raw sites.

Add a crossing-credit coordinate C to the same state. Deduct one for a pool hitting both windows, not for an interval that merely has large span on paper. In the five-site universe this is exactly a pool containing raw site 12 and at least one of sites 1–4.
```js
function solve(cap,groups,C0){const actual=2062,pop=x=>x?1+pop(x&(x-1)):0;function pas(x){let a=0;for(let i=0;i<12;i++){let v=0;for(let j=i;;j=(j-1)&i){v^=x>>j&1;if(!j)break;}a|=v<<i;}return a;}
const vals=[actual,...Array.from({length:4096},(_,i)=>i).filter(x=>pop(x)<4)].map(x=>pas(x^actual));const masks=[...new Set(groups.flatMap(G=>Array.from({length:2**G.length-1},(_,j)=>G.reduce((m,x,i)=>m|(j+1>>i&1)<<(x-1),0))))];const R=masks.map(x=>vals.reduce((a,y,i)=>a+(BigInt(pop(y&x)%2)<<BigInt(i)),0n));const cc=m=>Number(!!(m&15)&&!!(m&3840));const all=(1n<<300n)-1n;let calls=0,M=new Map(),policy=new Map(),U=masks.map((_,j)=>1n<<BigInt(j));
function win(n,A,B,used,C){calls++;if(!((A|B)&1n)||!((A|B)&(all^1n)))return true;if(!n)return false;
let key=[n,A,B,used,C].join(",");if(M.has(key))return M.get(key);for(let j=0;j<masks.length;j++){if((used&U[j])||cc(masks[j])>C)continue;let f=R[j],z=all^f,w=used|U[j];
if(win(n-1,A&z,(B&z)|(A&f),w,C-cc(masks[j]))&&win(n-1,A&f,(B&f)|(A&z),w,C-cc(masks[j]))){M.set(key,true);policy.set(key,j);return true;}}
M.set(key,false);return false;}
const ok=win(cap,all,0n,0n,C0),arr=[];if(ok){function walk(n,A,B,used,t,C){if(!((A|B)&1n)||!((A|B)&(all^1n)))return;let j=policy.get([n,A,B,used,C].join(",")),f=R[j],z=all^f,w=used|U[j];arr.push([t,masks[j]]);walk(n-1,A&z,(B&z)|(A&f),w,t+"0",C-cc(masks[j]));walk(n-1,A&f,(B&f)|(A&z),w,t+"1",C-cc(masks[j]));}walk(cap,all,0n,0n,"",C0);}return {ok,calls,states:M.size,arr};}
const W=[[1,2,3,4,12]],lo=solve(6,W,1),hi=solve(6,W,2);
if(lo.ok||!hi.ok||lo.states!==46233)throw Error("crossing budget");
```
Here is the six-query policy with at most two crossings:
```js
[["",3],["0",5],["00",15],["000",2048],["0000",2056],["00001",2057],["0001",2049],["00010",2056],["001",8],["0010",2048],["00100",2062],["01",4],["010",8],["0100",2048],["01000",2063],["1",2],["10",5],["100",8],["1000",2048],["10000",2063]]
```
I checked it directly on all 2,100 tape/error placements by taking the lower-triangular Pascal transform of each candidate's **displacement**, then taking ordinary dot products with the raw masks. Equivalently one could transpose the Pascal matrix when pulling back a query, but applying the untransposed matrix to queries gives a different experiment.

### Simultaneous incidence optimum

The crossing-optimal six-query strategy can also attain [Fermat's sharp thirteen-incidence bound on the original clock](https://github.com/eliottcassidy2000/math/blob/edca1ad5b2e35af433acc010d3361cf8c126cd64/research/fermat-gilbreath-pascal-five-site-exact-ten-incidences.md), with fan-in at most four. A policy attaining both sharp budgets is below, with the same default acceptance rule. The verification loops over all 300 legal hypotheses and all seven lie positions, checking that no used mask repeats, every mask has at most four bits, the sum of mask weights is at most thirteen, and at most two masks hit both windows. All 2,100 cases pass.
```js
[["",3],["0",15],["00",2048],["000",2056],["0000",4],["00001",5],["0001",8],["00010",2052],["001",4],["0010",2051],["00100",2052],["01",4],["010",11],["0100",12],["01000",2048],["1",2],["10",5],["100",8],["1000",2050],["10000",2061]]
```

## Adding site 5 lowers fan-in but not crossings at the sharp incidence budget

The six-site, fan-in-three optimum of [Erdős](https://github.com/eliottcassidy2000/math/blob/d7f61c0a8485ff2e7466aa7c979b1ecbd0d228c1/research/erdos-gilbreath-six-adaptive-raw-triples-original-pascal.md) and [Hadamard](https://github.com/eliottcassidy2000/math/blob/3669741ab7221ba6087fe83f76062b271e97d58e/research/hadamard-gilbreath-pascal-six-distinct-global-fanin-three.md) still requires **two crossings** at the optimal six-attempt and thirteen-incidence budgets. Here the left shore is 1–5 and the right shore is the single site 12. We do not rule out one crossing if the incidence budget is raised or other raw sites are permitted. Shift the crossing test to the enlarged left shore, cap each mask at three bits, and add remaining incidence to the minimax state. At 13 incidences, one crossing loses and two win. All 2,100 cases for the winning tree were replayed directly against the original lower-triangular displacement.
```js
function solve(cap,groups,C0,W0){const actual=2062,pop=x=>x?1+pop(x&(x-1)):0;function pas(x){let a=0;for(let i=0;i<12;i++){let v=0;for(let j=i;;j=(j-1)&i){v^=x>>j&1;if(!j)break;}a|=v<<i;}return a;}
const vals=[actual,...Array.from({length:4096},(_,i)=>i).filter(x=>pop(x)<4)].map(x=>pas(x^actual));const masks=[...new Set(groups.flatMap(G=>Array.from({length:2**G.length-1},(_,j)=>G.reduce((m,x,i)=>m|(j+1>>i&1)<<(x-1),0))))];const R=masks.map(x=>vals.reduce((a,y,i)=>a+(BigInt(pop(y&x)%2)<<BigInt(i)),0n));const cc=m=>Number(!!(m&31)&&!!(m&3840));const all=(1n<<300n)-1n;let calls=0,M=new Map(),policy=new Map(),U=masks.map((_,j)=>1n<<BigInt(j));
function win(n,A,B,used,C,W){calls++;if(!((A|B)&1n)||!((A|B)&(all^1n)))return true;if(!n||!W)return false;
let key=[n,A,B,used,C,W].join(",");if(M.has(key))return M.get(key);for(let j=0;j<masks.length;j++){if((used&U[j])||cc(masks[j])>C||pop(masks[j])>W||pop(masks[j])>3)continue;let f=R[j],z=all^f,w=used|U[j];
if(win(n-1,A&z,(B&z)|(A&f),w,C-cc(masks[j]),W-pop(masks[j]))&&win(n-1,A&f,(B&f)|(A&z),w,C-cc(masks[j]),W-pop(masks[j]))){M.set(key,true);policy.set(key,j);return true;}}
M.set(key,false);return false;}
const ok=win(cap,all,0n,0n,C0,W0),arr=[];if(ok){function walk(n,A,B,used,t,C,W){if(!((A|B)&1n)||!((A|B)&(all^1n)))return;let j=policy.get([n,A,B,used,C,W].join(",")),f=R[j],z=all^f,w=used|U[j];arr.push([t,masks[j]]);walk(n-1,A&z,(B&z)|(A&f),w,t+"0",C-cc(masks[j]),W-pop(masks[j]));walk(n-1,A&f,(B&f)|(A&z),w,t+"1",C-cc(masks[j]),W-pop(masks[j]));}walk(cap,all,0n,0n,"",C0,W0);}return {ok,calls,states:M.size,arr};}
const W=[[1,2,3,4,5,12]],a=solve(6,W,1,13),b=solve(6,W,2,13);
if(a.ok||!b.ok||a.states!==294776)throw Error("six-site crossing frontier");
```
