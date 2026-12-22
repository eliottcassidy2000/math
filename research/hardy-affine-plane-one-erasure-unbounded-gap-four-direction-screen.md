# Affine-plane one-erasure surcharge: growing line-count obstruction and exact larger grids

2026-12-22. Extends the [3x3 affine-plane online cover gap](https://github.com/eliottcassidy2000/math/blob/f9e8feaeb09e16128a8292b3f7fc0ee2c1c97d77/research/hardy-jordan-arbitrary-incidence-fault-law-online-cover-value.md), and Euler's [shared-line mixed-fault law](https://github.com/eliottcassidy2000/math/blob/651c04b83728bef1bfc5593ea9c71f06374fbc62/research/euler-jordan-shared-interval-mixed-fault-law.md) plus [Erdős's arbitrary-support reduction](https://github.com/eliottcassidy2000/math/blob/c2b51934cd61fd608d3427ae7ab6e5d6782e841a/research/erdos-arbitrary-support-noisy-tuple-online-cover-tournament-two-deletion.md). A single erased line has an unbounded chronological surcharge even on square matrices with four read directions. Exact larger examples, including all six directions of the 5×5 affine plane. Marked incidence only, not valid-partition or unlabeled tournament reconstruction.

## All-order lower and upper bound

For an affine plane of order q>=2 use all q named lines in each of m chosen parallel classes, m>=b+1, and demand b-fold point coverage with one online erasure. Let G count successful names.

    K_b(1)=bq,
    bq+min(q-1,ceil(bq/(m-1))) <= G <= bq+q-1.

Offline equality follows by counting incidences (each selected line hits q points), then choosing b intact parallel classes. For the online lower, take a proposed success cap bq+s with s<q-1. Let n_i be the count of selected lines in direction i. For any missing line L of direction i, the sum of all point coverage multiplicities on L is exactly N-n_i for N selected lines: no selected parallel line meets it, every other selected line meets it once. A b-cover with N<=bq+s consequently has n_i<=s in every incomplete direction.

A clean affordable path is either a cover with each n_i<=s, or eventually has some direction with s+1 successes. In the latter case that direction is incomplete (s+1<q); to finish affordably it MUST be completed. Erase the first subsequent attempt in that direction. No eventual cover at budget bq+s can now contain the s+1 successful lines while leaving its inevitable erased line missing. In the former case all directions incomplete, and if h=N-bq<=s we have n_i<=h, N<=mh, hence bq<=(m-1)h. If (m-1)s<bq, impossible. These alternatives exhaust all clean strategies, so the lower follows. The upper is serial selection of b whole classes, discarding an erased class and replacing it with a fresh one, stranding at most q-1 successful reads. If m=b+1 this is exact at every q.

For b=2 and m=4, each point has four named readers, so one tuple lie and one announced erasure are feasible. The [general mixed-fault theorem](https://github.com/eliottcassidy2000/math/blob/f9e8feaeb09e16128a8292b3f7fc0ee2c1c97d77/research/hardy-jordan-arbitrary-incidence-fault-law-online-cover-value.md) adds two attempts to G. Thus the four-direction online penalty is at least min(q-1,ceil(2q/3)): an unbounded difference between 2q+2 offline attempts and actual adaptive cost from one late failure.

## Exact full 5×5 result

Use all six parallel classes. At q=5,s=3 a path with no committed direction would finish with at most three per direction. Any smaller such double-cover could be padded to 13 selected lines while respecting these caps (capacity 18). By translation and affine direction transitivity any such nonempty cover could include the named vertical line x=0. The explicit independent anchored subset replay below finds 11,310 size-13 double-covers of the 29-other-line possibilities, none within the caps. Counting incidences with lines gives 11,310*30/13=26,100 total double covers. The cap obstruction and serial upper meet:

    G=14, exact mixed attempts=16, offline prediction=12.

The same audit gives 21 anchored size-seven double-covers of the full order-three plane, none with the cap of one; total36. In this case the all-order bound already gives G=8.

## Four directions at primes 5,7,11,13: exact maximum surcharge q-1

For the particular directions x=a, y=b, y=x+c, y=2x+d over F_q, there is a much cheaper complementary test. At the putative cap N=3q-2, s=q-2, every direction must have at most q-2 successful lines on any affordable clean path; if not, the preceding committed-direction erasure defeats it. The sets of omitted line labels A,B,C,D therefore have each size at least two and total q+2. Since the available four lines through any point must leave at least two selected, no triple of omitted lines may meet. A,B can be translated independently so that 0 belongs to both. The triple-concurrency conditions are exactly

    C disjoint from B-A,
    D disjoint from (B-2A) union (C-A) union (2C-B).

The first eliminates vertical/horizontal/slope-one concurrence; the three terms of the second eliminate the other three direction triples. All operations are in F_q and no restrictions within one parallel direction are needed.

Enumerate anchored A,B and each allowed C; the remaining allowed D capacity immediately decides whether total q+2 is possible, including each size at least two. At q=5 the total is too small for four such sets; at q=7,11,13 the exact reduced checks are 360, 99,405 and 1,048,446 respectively, none survives. A smaller capped clean cover could be padded to N with caps (or if 4s<N cannot exist in the first place). Thus no capped clean path exists and the erasure obstruction forces G>=3q-1; the serial upper is equal. The exact mixed budgets (one lie, one erasure) on these four-direction prime squares are:

| q | offline successes | live successes | attempts |
|---:|---:|---:|---:|
| 5 | 10 | 14 | 16 |
| 7 | 14 | 20 | 22 |
| 11 | 22 | 32 | 34 |
| 13 | 26 | 38 | 40 |

The order-7 result was also checked by an independent selected-line bitmask enumeration: 879,795 anchored choices respecting caps and total 19, zero double-covers. No all-prime exact q-1 formula is claimed; the general lower above holds without this specific four-direction choice. 

## Proof-method crosswalk

- [Riemann's minimum Latin contact trade](https://github.com/eliottcassidy2000/math/blob/ffbcf061e6677e53e9647d519121afc4152a58b2/research/riemann-witt-latin-contact-register-minimum-fault-neighbors.md) forces a global Cartesian disagreement shape from restrictions along each line. Here summing coverage on a missing line forces an entire direction not to have been overcommitted.
- [Fixed-edge Paley plane rank](https://github.com/eliottcassidy2000/math/blob/833e5afd2ed62352b3aed0bea6a4da720e3c32f1/research/paley-trace-affine-plane-rank-p-cubed.md) distinguishes missing marked endpoints from an aggregate polynomial rank; here deleting a named line rather than a direction count is what invalidates a live completion.
- [Petersen trap cuts and affine planes as dual binary observers](https://github.com/eliottcassidy2000/math/blob/5e82507322d3cc74d64f70e03ab50f139e1f3b14/research/erdos600_petersen_cut_plane_dual_binary_readout.md) prices one further adaptive bit through the actual remaining ambiguity. The present additive penalty is not one extra bit from that same model; it is the chronological cover cost before fault correction.

## Replay A: full planes

```js
function check(q,m,b,B,s){let U=(1<<(q*q))-1,Q=[];for(let a=0;a<m;a++)for(let h=0;h<q;h++){let v=0;for(let x=0;x<q;x++)for(let y=0;y<q;y++)if(a===m-1?x===h:(y-a*x+q*q)%q===h)v|=1<<(x*q+y);Q.push(v)}
// independent DFS complete on anchored line. Count double covers and capped ones. 
let anchor=(m-1)*q,arr=Q.filter((_,i)=>i!==anchor),dir=Q.map((_,i)=>Math.floor(i/q)).filter((_,i)=>i!==anchor),a=Array(m).fill(0);a[m-1]=1;let cnt=0,cap=0,leaves=0;function rec(start,left,once,twice,over){if(!left){leaves++;if(twice===U){cnt++;if(!over)cap++}return}for(let i=start;i<=arr.length-left;i++){let j=dir[i];a[j]++;rec(i+1,left-1,once|arr[i],twice|(once&arr[i]),over||a[j]>s);a[j]--}}
rec(0,B-1,Q[anchor],0,false);return{q,m,B,cnt,cap,leaves,all:cnt*m*q/B}}
text(check(3,4,2,7,1));text(check(5,6,2,13,3));
```

Replay B: complementary four-direction cap test.

```js
function capped(q){let U=(1<<q)-1,pop=new Uint8Array(1<<q);for(let i=1;i<=U;i++)pop[i]=pop[i>>1]+(i&1);function dif(A,B,mul=1){let s=0;for(let i=0;i<q;i++)if(A>>i&1)for(let j=0;j<q;j++)if(B>>j&1)s|=1<<((mul*i-j+q)%q);return s}
let list=Array.from({length:q+1},()=>[]);for(let s=1;s<=U;s+=2)if(pop[s]>=2)list[pop[s]].push(s);
let trials=0;for(let a=2;a<=q-4;a++)for(let b=2;b<=q-a-2;b++)for(let A of list[a])for(let B of list[b]){let X=U^dif(B,A),H=dif(B,A,1);let Y=U;let dblA=0;for(let i=0;i<q;i++)if(A>>i&1)dblA|=1<<((2*i)%q);Y^=dif(B,dblA);for(let C=X;C;C=(C-1)&X){let c=pop[C],d=q+2-a-b-c;if(c<2||d<2||d>pop[Y])continue;trials++;let Z=Y&~dif(C,A)&~dif(C,B,2);if(pop[Z]>=d){let D=0;for(let i=0;i<q;i++)if((Z>>i&1)&&pop[D]<d)D|=1<<i;return {q,trials,A,B,C,D,sizes:[a,b,c,d],witness:true}}}}
return {q,trials,witness:false}}
for(let q of [5,7,11,13])text(capped(q));
```

Replay C: independent selected-line q7 cap control.

```js
function test(q,m,b,s){let W=b*q+s,U=(1n<<BigInt(q*q))-1n,Q=[];for(let a=0;a<m;a++){let L=[];for(let h=0;h<q;h++){let v=0n;for(let x=0;x<q;x++)for(let y=0;y<q;y++)if(a===m-1?x===h:(y-a*x+q*q)%q===h)v|=1n<<BigInt(x*q+y);L.push(v)}Q.push(L)}
let choices=Q.map(L=>{let C=Array.from({length:s+1},()=>[]);for(let mask=0;mask<1<<q;mask++){let count=0,v=0n;for(let j=0;j<q;j++)if(mask>>j&1){count++;v|=L[j]}if(count<=s)C[count].push([v,mask]);}return C});
let first=choices[0];for(let a of first)a.splice(0,a.length,...a.filter(([v,mask])=>mask&1));let visited=0,good=0,example=null;function rec(i,rem,once,twice,counts,labels){if(i===m){visited++;if(twice===U){good++;if(!example)example={counts,labels}}return}let lo=Math.max(0,rem-s*(m-i-1)),hi=Math.min(s,rem);for(let j=lo;j<=hi;j++)for(let [v,mask] of choices[i][j])rec(i+1,rem-j,once|v,twice|(once&v),counts.concat(j),labels.concat(mask))}
rec(0,W,0n,0n,[],[]);return{q,m,s,W,visited,good,example}}
for(let q of [5,7])text(test(q,4,2,q-2));
```

Next: analyze the four-set additive nonconcurrency inequality at general primes and whether the full-plane surcharge remains q-1 beyond order five. No open target solved.
