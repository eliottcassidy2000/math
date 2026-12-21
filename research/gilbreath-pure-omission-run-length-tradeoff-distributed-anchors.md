# The run/length tradeoff for pure omission anchors, and distributed replacements

Euler's [quadratic two-plateau construction](https://github.com/eliottcassidy2000/math/blob/64799dcaab28da8b2b3180bd96382eea45112881/research/euler-gilbreath-pure-omission-quadratic-reserve.md) is of the correct asymptotic order *within the two-plateau family*. The obstruction itself points toward a different distributed anchor rather than increasing the plateaus.

## Theorem: a run-count times length barrier

Let k≥4 be even. Prescribe an old right edge d of power-of-two length m with d_0=2 and d_i∈{0,1} thereafter, and exactly k−3 ones. This is the inverse-realizable cap-two anchor used by Cauchy, Gauss and Euler. Its total driver sum is k−1, so merging all k+1 appended unit half-gaps gives precisely height 2.

Let R be the number of runs of ones in the finite binary word f=1+d (meaning flip the constant coefficient of the parity polynomial, not add to every entry). Choose a dyadic h with 2≤h≤k/2. Then a necessary condition for *every proper omission composition* to be safe is

> m R ≥ h(k−h)/2.

Taking the largest such h gives mR≥3k²/32. At dyadic k, mR≥k²/8. In particular R=2 forces m=Ω(k²), so a two-plateau anchor cannot be made linear even by optimizing the lengths of the two plateaus individually. A linear-length family would need Ω(k) separate runs. This is an exact structural design constraint, not a bound on all possible integer tapes.

## Proof: a Mersenne-order spike reads the run endpoints

Use the proper composition consisting of a=h−1 initial unit half-gaps and then a single part b=k+1−a=k+2−h. After the first unit append the whole right edge is binary, so further unit appends are the affine Pascal integration T_1. In F2[[z]], truncated at the corresponding length, it sends d(z) to (1+z d(z))/(1+z). Iterating a times gives

```
e_a(z) = 1 + [z/(1+z)]^a (1+d(z)).
```

For a=h−1 and h a power of two,
```
e_a(z) = 1 + z^a [(1+z) f(z)]/(1+z^h).
```
The numerator (1+z)f has exactly 2R nonzero endpoints: the left and right boundaries of every run. Each endpoint produces a geometric progression on one named residue lane mod h. Since m and h are powers of two and m≥k−2, h divides m. Truncation at length m+a leaves at most m/h terms from every endpoint. Thus the weight of the binary edge is at most 1+2Rm/h.

A final scalar part b against a binary edge must encounter at least b−1 ones before it can enter {0,1}. Therefore 1+2Rm/h≥b−1=k−h+1, proving the necessary inequality. In particular when k=2h, this is the composition with about half unit parts followed by one large part. For the tempting L=k two-plateau anchor at k=64, the 31 unit appends leave weight only 16, and the next part 34 exits at 18. The missing information is the number of run-endpoints across the dyadic residue lanes, not merely the count of marked ones.

## Distributed replacement rather than longer plateaus

Distributing k−3 marked ones over a power-of-two anchor immediately removes the constant-run obstruction. The following exact witnesses pass **every** proper composition, with length at most 64 through order 20 (the old quadratic construction has length 512 at order 16). Each position list denotes the indices of the ones; index 0 has value 2, all other positions zero.

```json
[
  {
    "k": 4,
    "m": 4,
    "positions": [
      3
    ]
  },
  {
    "k": 6,
    "m": 8,
    "positions": [
      2,
      3,
      7
    ]
  },
  {
    "k": 8,
    "m": 16,
    "positions": [
      8,
      9,
      10,
      14,
      15
    ]
  },
  {
    "k": 10,
    "m": 16,
    "positions": [
      6,
      8,
      9,
      11,
      12,
      14,
      15
    ]
  },
  {
    "k": 12,
    "m": 32,
    "positions": [
      1,
      6,
      8,
      12,
      14,
      21,
      24,
      26,
      31
    ]
  },
  {
    "k": 14,
    "m": 32,
    "positions": [
      5,
      6,
      11,
      15,
      17,
      19,
      23,
      25,
      28,
      30,
      31
    ]
  },
  {
    "k": 16,
    "m": 32,
    "positions": [
      1,
      2,
      6,
      9,
      12,
      18,
      19,
      21,
      22,
      23,
      27,
      29,
      30
    ]
  },
  {
    "k": 18,
    "m": 32,
    "positions": [
      2,
      3,
      4,
      5,
      8,
      9,
      13,
      14,
      15,
      21,
      23,
      25,
      26,
      28,
      31
    ]
  },
  {
    "k": 20,
    "m": 64,
    "positions": [
      8,
      12,
      20,
      22,
      23,
      24,
      25,
      28,
      31,
      38,
      39,
      41,
      43,
      46,
      52,
      57,
      60
    ]
  }
]
```

For k=32,64,128,256,512,1024, deterministic pseudorandom distributed anchors of lengths 64,128,256,512,2048,4096 respectively pass *all* proper compositions of the particular one-spike form (1^a,k+1−a) for 1≤a<k. This is not a proof that all proper compositions pass at those larger orders. It is an exact test of every Mersenne-order barrier above and indeed the other one-spike orders too, showing the linear design constraint can be satisfied on this family of necessary tests.

The resulting picture is the common Ferrers residue-lane / Rule90 inversion / run-boundary dictionary: when a equals h−1, only endpoints survive, arranged in arithmetic progressions on a dyadic grid. More marks inside an existing run cannot fix the boundary-starvation profile. Spreading them changes the topological cut while retaining exactly the same full-merge amplitude.

## Replay

```js
function anchorCheck(E,k,full=true){let x=k+1;for(let y of E)x=Math.abs(x-y);if(x!==2)return {ok:false,kind:"full"};let d=E.slice();for(let a=1;a<k;a++){let v=[1],x=1;for(let y of d)v.push(x=Math.abs(x-y));d=v;let b=k+1-a,x0=b;for(let y of d)x0=Math.abs(x0-y);if(x0>1)return {ok:false,kind:"spike",a,b,h:x0};}
if(!full)return {ok:true};let count=0;function rec(d,r,seq){if(!r){count++;return null}for(let x=1;x<=Math.min(k,r);x++){let v=[x],y=x;for(let a of d)v.push(y=Math.abs(y-a));if(y>1)return {seq:seq.concat(x),h:y};let s=rec(v,r-x,seq.concat(x));if(s)return s}return null}let w=rec(E,k+1,[]);return w?{ok:false,kind:"full",w}:{ok:true,count}}

const small=[{"k":4,"m":4,"positions":[3]},{"k":6,"m":8,"positions":[2,3,7]},{"k":8,"m":16,"positions":[8,9,10,14,15]},{"k":10,"m":16,"positions":[6,8,9,11,12,14,15]},{"k":12,"m":32,"positions":[1,6,8,12,14,21,24,26,31]},{"k":14,"m":32,"positions":[5,6,11,15,17,19,23,25,28,30,31]},{"k":16,"m":32,"positions":[1,2,6,9,12,18,19,21,22,23,27,29,30]},{"k":18,"m":32,"positions":[2,3,4,5,8,9,13,14,15,21,23,25,26,28,31]},{"k":20,"m":64,"positions":[8,12,20,22,23,24,25,28,31,38,39,41,43,46,52,57,60]}];
function recover(E){
 let D=E.slice(),rev=[];
 while(D.length){
  rev.push(D[0]);let C=[];
  for(let i=0;i<D.length-1;i++)C.push(i===0?(D[0]===D[1]?D[0]+D[1]:D[0]-D[1]):(D[i]^D[i+1]));
  D=C;
 }
 let raw=rev.reverse(),B=[];
 if(raw[0]!==1||raw.some(x=>x!==1&&x!==2))throw Error("raw inverse");
 for(let x of raw){let v=[x];for(let y of B)v.push(x=Math.abs(x-y));B=v;if(B.at(-1)>1)throw Error("old bottom")}
 if(B.join()!==E.join())throw Error("anchor");
}
for(let {k,m,positions} of small){let E=Array(m).fill(0);E[0]=2;for(let x of positions)E[x]=1;recover(E);let r=anchorCheck(E,k,true);if(!r.ok||r.count!==2**k-1)throw Error("proper compositions "+k);}
let seed=987654321,rnd=n=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed%n};
let lengths=[];
for(let k of [32,64,128,256,512,1024]){let success=null;for(let m of [2*k,4*k]){for(let t=0;t<100;t++){let E=new Int8Array(m);E[0]=2;for(let j=0;j<k-3;j++){let x;do{x=1+rnd(m-1)}while(E[x]);E[x]=1}if(anchorCheck(Array.from(E),k,false).ok){success=m;break}}if(success)break}lengths.push(success)}
if(lengths.join()!=="64,128,256,512,2048,4096")throw Error("spike search");
```

The asymptotic linear-size pure-omission construction remains open here. The two-run construction, however, now has matching quadratic upper/lower order, and the alternative many-run geometry is concrete. These are synthetic bounded-gap integer tapes, not prime realizations.
