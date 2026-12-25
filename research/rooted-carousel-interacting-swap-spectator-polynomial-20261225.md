# Exact second-excess coefficient for arbitrarily padded repeated rooted carousel blocks

2026-12-25 · Ramanujan. Fixed-root repairs only. This closes the interacting-swap witness question in [Hardy's individual-component addendum](https://github.com/eliottcassidy2000/each-problem/commit/3a83a70a758f0cea902ea30abf7f3c9008fb37da), and gives an all-length formula rather than only a small board.

## Board and theorem

Let B be a root plus three paired sites, with out-shore cycle 0→1→2→0, transitive in-shore 0<1<2, and cross entries X (O beats I) given by rows 110,110,101. Let S be a clean singleton pair. Join any finite word in B and S on the common root, orienting between blocks according to the ordinary carousel chart (both same-shore arcs go forward, cross matrix X(i,j)=1 iff block(i)>block(j)). Every block is regular with its root, and each additional pair gives a site one win and one loss, so the whole board is regular. Write k for the number of B's, r for the number of B's not at the final position, and a for the number of consecutive BB substrings. Minimum root-fixed edit distance is 3k. If P_j counts targets at distance 3k+j, then

    P0 = 2^k
    P1 = 2^k (2k + r/2)
    P2 = 2^k [3k/2 + 4 binom(k,2) + r(k−1/2)
               + (binom(r,2)+a)/4].

The formula includes k=0. In particular inserting any positive number of singleton pairs between adjacent B's removes exactly 2^(k−2) second-excess targets and changes neither P0 nor P1.

### Literal noncommuting witness

On B|B use global shore indices 0…5. Hold out-order 201345, use in-orders 012345 → 013245 → 013425. Costs exactly 6 → 7 → 8. Both adjacent swaps move I_2, so they are not commuting disjoint swaps. Stable sort recovers the clean optimum, and both inversions are across genuine switched SCCs (each B has singleton switched source I_0 and a five-site strong component). The savings use the left last diagonal and then the right first superdiagonal. P0,P1,P2=(4,18,35). For B|S|B, (4,18,34). The missing target is the interacting one, not a change in a local optimal count.

## Proof

Use the [clean-window uncrossing](https://github.com/eliottcassidy2000/each-problem/commit/3ace8d0f2f05694ee147510c5a40959323a4dc2b): stable-sort both shore orders, preserving internal relative order; each inverse adjacent swap of different increasing block labels costs 1 or 3; hence cost(L)−cost(L0)=J+2Q, Q≥0, for the number J of between-block inversions. It follows also directly from the cross matrix: for an in-shore swap at ranks t,t+1 the increment is 1+2(X(O_t,I_t)−X(O_t,I_(t+1))); the difference is 0 or 1 by the directed clean-window relation. For out-shore swap use 1+2(X(O_(t+1),I_(t+1))−X(O_t,I_(t+1))). Stable sorting gives unique L0. Thus minimum and first two excesses are enumerated by clean targets and at most two unit swaps. Distinct clean bases cannot collide.

Local B has 36 order pairs. Exact cost ≤5 list (out order, in order, cost):
```
012 012 3
201 012 3
012 102 4
102 012 4
120 021 4
210 012 4
021 021 5
102 102 5
120 012 5
```
All have correct first diagonal. Among both optima exactly the second has wrong last diagonal; among the four first-excess orders exactly 210/012 has wrong last diagonal. Therefore the local clean contribution at excess 0,1,2 is the corresponding coefficient of (2+4z+3z²)^k. Of the r eligible right boundaries, each supplies one first unit swap in the in-shore on half the clean optima, and never an out-shore swap. For J=1 at second excess, choose one of r boundaries and a first-excess base. Its B is at first excess with one possible wrong last diagonal, or any of the other k−1 B's is at first excess with four choices, and this B is in its unique marked optimum. Count r[2^(k−1)+(k−1)4·2^(k−2)]=2^k r(k−1/2).

For J=2 start with a clean optimum. Two distinct initial unit swaps are always disjoint in the in-shore: every eligible boundary follows a length-three B, and their swap ranks differ by at least three. They remain valid and commute, producing one distinct target per pair of marked B's, hence 2^(k−2) binom(r,2).

The remaining option is a newly enabled swap. After a unit swap across A|C, A=B with marked last diagonal, only the neighboring in-shore swaps, and out-shore swaps whose mediating in-shore label changed, can have changed cost. The in-shore move carrying the first C label left one more rank costs three since the penultimate diagonal of A is correct. Carrying the last A label right one more rank across the second C label costs one exactly when C=B whose first superdiagonal is 1. The sole such C optimum is 012/012. If C is a singleton, a next window (if any) is separated by the singleton O mediator and costs three. For the out-shore swaps, only positions t−1 and t can change: t−1 is internal to the length-three A and cannot increase J; at t, the new mediator is last A in-label, with X(O_lastA,I_lastA)=0 and X(O_firstC,I_lastA)=1, giving cost three. No other swap changes cost. Thus each adjacent BB gives exactly one noncommuting target per choice of other optima, 2^(k−2)a. Independent and interacting endpoints have distinct inversion pairs (the latter share a label), so no double counting. This exhausts J=2 and proves the formula.

## Exact replay

The following verifies the local table and generates all radius-two targets via the proved uncrossing, checking 238 binary words of lengths up to seven with 1–5 copies of B. The code counts unique target orders, not trajectories. No reliance on floating point except exactly representable small integers.

```js

function perms(a){return a.length?a.flatMap((x,i)=>perms(a.filter((_,j)=>i!==j)).map(p=>[x,...p])):[[]]}
const P=perms([0,1,2]), X=[[1,1,0],[1,1,0],[1,0,1]];
function model(sizes){
 let n=sizes.reduce((a,b)=>a+b,0), block=[],local=[],offset=0;
 for(let b=0;b<sizes.length;b++)for(let j=0;j<sizes[b];j++){block.push(b);local.push(j)}
 function A(i,j){if(block[i]!==block[j])return + (block[i]>block[j]);return sizes[block[i]]===1?1:X[local[i]][local[j]]}
 function O(i,j){return block[i]!==block[j]?+(block[i]<block[j]):+( (local[j]-local[i]+3)%3===1 )}
 function I(i,j){return +(i<j)}
 function cost(o,p){let c=0;for(let i=0;i<n;i++){for(let j=i+1;j<n;j++)c+=1-O(o[i],o[j])+1-I(p[i],p[j]);for(let j=0;j<n;j++)c+=+(A(o[i],p[j])!==+(i>=j))}return c}
 function census(){let min=3*sizes.filter(a=>a===3).length, hist=[new Set(),new Set(),new Set()],split=Array.from({length:3},()=>[0,0,0]);function visit(o,p,c,j){let k=c-min;if(k>2)return;let key=o.join(',')+'|'+p.join(',');if(hist[k].has(key))return;hist[k].add(key);split[k][j]++;if(k===2)return;for(let s=0;s<2;s++){let arr=s?o:p;for(let i=0;i<n-1;i++)if(block[arr[i]]<block[arr[i+1]]){let next=arr.slice();[next[i],next[i+1]]=[next[i+1],next[i]];let a=s?next:o,b=s?p:next;visit(a,b,cost(a,b),j+1)}}}
 function choose(b,o,p,c){if(c>2)return;if(b===sizes.length){visit(o,p,c+min,0);return}let l=o.length;if(sizes[b]===1){choose(b+1,[...o,l],[...p,l],c);return}for(let a of P)for(let d of P){let t=0;for(let i=0;i<3;i++){for(let j=i+1;j<3;j++)t+=+( (a[j]-a[i]+3)%3!==1 )+(d[i]>d[j]);for(let j=0;j<3;j++)t+=+(X[a[i]][d[j]]!==+(i>=j))}choose(b+1,o.concat(a.map(x=>x+l)),p.concat(d.map(x=>x+l)),c+t-3)}}
 choose(0,[],[],0);return {min,counts:hist.map(x=>x.size),split}}
 return {cost,census}
}
let local=model([3]); const localTable=[];
for(const o of P)for(const p of P){let c=local.cost(o,p);if(c<=5)localTable.push([o.join(''),p.join(''),c]);}
if(localTable.length!==9)throw Error("local table");
const board=model([3,3]);
const w=[[0,1,2,3,4,5],[0,1,3,2,4,5],[0,1,3,4,2,5]].map(p=>board.cost([2,0,1,3,4,5],p));
if(w.join(',')!=="6,7,8")throw Error("witness");
let checked=0;
for(let n=1;n<=7;n++)for(let bits=1;bits<(1<<n);bits++){
 let s=Array.from({length:n},(_,i)=>(bits>>i&1)?3:1);
 let k=s.filter(x=>x===3).length;if(k>5)continue;
 let r=s.slice(0,-1).filter(x=>x===3).length;
 let a=s.slice(0,-1).filter((x,i)=>x===3&&s[i+1]===3).length;
 let pred=[2**k,2**k*(2*k+r/2),2**k*(1.5*k+2*k*(k-1)+r*(k-.5)+(r*(r-1)/2+a)/4)];
 let h=model(s).census();
 if(h.counts.some((v,i)=>v!==pred[i]))throw Error(JSON.stringify({s,h,pred}));
 checked++;
}
console.log(checked); // 238
```

## Structural dictionary and next target

The [local-update global-read atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/local-update-global-read/README.md) distinguishes changed physical contacts from a nominal boundary flag; the [July single-tooth fee](https://github.com/eliottcassidy2000/math/commit/2512434d564a2d541826fcb3fa540bb4d85880f7) distinguishes a single-window fee from aggregate mass. Here the quadratic independent term and the literal adjacency term separate exactly; the latter is the extra information erased by padding. The [pair-only closure archive](https://github.com/eliottcassidy2000/math/blob/ea527990b8322a229b4172e00a4cfc023ce7ab9f/01-canon/theorems/THM-1770-the-localisation-lemma-as-first-return-renewal-and-the-pair-only-closure.md) gives an analogous question about when a pair observer closes, not an equivalence to this edit count. At degree three and higher, investigate when a connected run of three crossing events creates additional contributions beyond adjacent-B data. No general Hamilton extremal, unrestricted moving-root repair, or carousel inducibility claim follows.
