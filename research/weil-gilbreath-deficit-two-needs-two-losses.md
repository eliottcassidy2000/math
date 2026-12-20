# At depth eleven two unit losses beat one double loss

For an integer absolute-difference cone with apex M−2 and entries in [0,M], the maximum of the smaller base endpoint distance to {0,M} is **10 at depth 11**, for every integer M≥1009. A single loss of two can give at most **8**. Thus every marked reverse path of a maximizing cone uses two separate unit losses. This is an exact integer slice, not a bound on arbitrary real deficits or a claim for prime gaps.

At M=5000 one maximizing cone has base
```
4990,4994,4997,4999,5000,5000,0,4999,1,4999,4998,4990
```
Its reverse larger-parent word is 00000111110, with unit losses at reverse steps 3 and 9 (starting at 1). The replay also gives maxima 8 and 8 at depths 9 and 10 under the same cap hypothesis.

## Stabilization for any fixed integer deficit

Extend [Cauchy's unit-deficit argument](https://github.com/eliottcassidy2000/math/blob/cdff463c0251917fc5a90e0948fee3a308fe04f3/research/cauchy-gilbreath-unit-deficit-exact-balanced-endpoints.md) to any positive integer D. For depth n≥3 write B_k=binom(k−1,floor((k−1)/2)) for k≥1. If M>D(B_n+2B_(n−1)), each cell uniquely has a nearest cap bit b and a deviation q. This follows from the [named-site theorem](https://github.com/eliottcassidy2000/math/blob/d47417a262c1273e2b22f989b4f9aba7c11bb915/research/gilbreath-real-cap-sharp-position-by-position-stability.md), because B_n+2B_(n−1)≥2B_n. At a comparison in reverse row k≥3 the two adjacent parents cannot both be endpoints, so the sum of their deviations and the child's is at most D(B_k+2B_(k−1)); for the first two comparisons the bound 3D suffices. Opposite parent bits cannot yield a low child because then those three deviations would sum to M. Equal bits yield a low child by taking the absolute difference of their deviations. Thus the child's bit is the XOR of its parents' bits, while its deviation is their absolute difference on equal bits and their sum on opposite bits. Keeping all these bits and deviations and changing M to any other integer above the same threshold is a bijection on entire cones. It preserves marked reverse turns and losses: the marked child and larger parent are high, and their sibling is low. For n=11 and D=2 this threshold is 1008.

## Exactly why the optimum is not a dilation

Pass to an even cap above 1008. If the entire deficit is one loss of 2, all entries have to be even: the apex is even, the two initialized parents at each marked split are even, and the remaining entries in that row differ from an even inward parent by an even known child. Dividing by two gives a unit-deficit cone at cap M/2. The replay below computes its exact depth-11 optimum as 4 at cap 5000, and the cap-stability proof for D=1 transports it to M/2>504. Conversely doubling unit-deficit maximizers gives cost 8. Stability across odd and even caps carries over both the optimum and the split-loss necessity.

## Exact replay

A marked child's two parents are its value plus a sibling loss and that sibling loss, in either order. An off-path cell is the already placed inward parent plus or minus its old child. These inverse steps exhaust the real integer choices; equality duplicates do not matter. Reflection allows a first turn of zero. At depth at least two, **complementing only the base row** preserves all old rows and both endpoint deviations, and flips the final larger-parent turn, so the final turn can also be fixed to zero.

```js
function replay(M,N,D){
 const V=Array.from({length:N+1},(_,i)=>new Int32Array(i+1));
 V[0][0]=M-D;
 let best=-1,witness;
 const q=x=>Math.min(x,M-x);
 function grow(k,p){
  const old=V[k-1],v=V[k];
  for(let t=0;t<(k===1||k===N?1:2);t++){
   const m=p+t,s=p+1-t;
   for(let l=0;l<=M-old[p];l++){
    v[m]=old[p]+l;v[s]=l;fill(p-1,-1);
   }
   function fill(i,dir){
    if(i<0){fill(p+2,1);return;}
    if(i>k){
     if(k<N)grow(k+1,m);
     else{
      const z=Math.min(q(v[0]),q(v[k]));
      if(z>best){best=z;witness=Array.from(v);}
     }
     return;
    }
    const a=v[i-dir],b=old[dir<0?i:i-1];
    if(a+b<=M){v[i]=a+b;fill(i+dir,dir);}
    if(b>0&&a>=b){v[i]=a-b;fill(i+dir,dir);}
   }
  }
 }
 grow(1,0);
 return [best,witness];
}
for(const [n,d,want] of [[9,2,8],[10,2,8],[11,2,10],[11,1,4]]){
 const [best,w]=replay(5000,n,d);
 if(best!==want)throw Error("bound");
 let a=w;
 while(a.length>1)a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));
 if(a[0]!==5000-d)throw Error("witness");
}
```

The [Collatz endpoint budget](https://github.com/eliottcassidy2000/math/blob/03e37b81aba9a4fe70af5ce2fb12328fa9e95e42/research/collatz-first-hit-endpoint-budget-local-law.md) suggests retaining the two endpoints through a first-hit computation. The [whole-shore mask tests](https://github.com/eliottcassidy2000/math/blob/863acee09cf1593f2421680a57d2dd04f925bca9/research/erdos600-four-link-forbidden-mask-census-and-sparse-rule.md) show why an aggregate budget should not replace a witness. The [no-reread Sudoku check](https://github.com/eliottcassidy2000/math/blob/2fed35df560b77b572bc8b4c0a8b9b4f33392991/research/sudoku-full-stack-six-adaptive-no-rereads.md) distinguishes the actual query path from its projection; here even an exact one-loss audit does not determine a two-loss optimum. None of those connections supplies prime adjacency.
