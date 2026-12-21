# The first joint Gilbreath fold is a full-rank arithmetic tensor

The [frozen mod-16 tensor construction](https://github.com/eliottcassidy2000/math/blob/d51ed8bf08e911d91316cacc6ac11d7224351057/research/gilbreath_mod16_joint_bilinear_transport_20261214.md) and [realized strict integer charts](https://github.com/eliottcassidy2000/math/blob/d51ed8bf08e911d91316cacc6ac11d7224351057/research/weil_gilbreath_tensor_transport_exact_census_realized_integer_charts_20261214.md) retain mixed residues by marking comparison gates. Here we isolate the first physical joint gate rather than changing a frozen chart. A single absolute-difference gate can have a mixed read of arbitrarily large exact tensor rank. There are fully verified consecutive-prime rectangles in which this gate is the *only* comparison-sign change, up to and including the first meeting of the edits.

## A local read with an exact integral budget

Align four finite source rows in a rectangle by perturbing the two endpoints independently while leaving the interior fixed. Define the mixed output K=output(1,1)−output(1,0)−output(0,1)+output(0,0). Any cell with a dependency interval missing an endpoint has K=0, without assumptions on signs. If there are n+1 initial entries the two probes first meet in the apex at depth n. Just before that gate, the **signed** comparison across the four inputs is additive, with entries d,d+a,d+b,d+a+b. This follows because its left and right parents depend on different endpoints. If all earlier comparison signs agree across the rectangle, then a and b have absolute values equal to the two input changes: each extremal source reaches its parent by a unique Pascal path with all coefficients ±1. Common tied comparisons make no exception: marking a zero with the same virtual sign gives a valid signed linear update in every corner.

The fold now reads exactly
     
    K = |d+a+b|−|d+a|−|d+b|+|d|.

This is zero if all four signed comparisons have the same weak sign. It can be nonzero even if both **individual** moves preserve the strict sign. When the base and the two individual moves have one strict sign and only the joint move crosses, the sharp formula is
     
    K = 2(|a|+|b|−|d|),   max(|a|,|b|)<|d|<|a|+|b|.

Indeed after reversing the common sign both edits must decrease d>0, so replace a,b by −|a|,−|b| and expand. For integer data the mixed response is at most 2(min(|a|,|b|)−1), and the witness with three half-gaps below attains equality with |a|=|b|=3. Without the strict-sign assumption the usual triangle inequality twice gives |K|≤2min(|a|,|b|) for any one additive comparison. This is the analytic wall of the tensor, not a second-order term of a linear frozen cone.

## One fold can carry arbitrarily many independent mixed channels

Take i,j in {0,…,m}; use positive parents 2m+2−2i and 1+2j. Their signed difference is 2(i+j)−(2m+1), and both individual axis comparisons and every joint comparison are strict. Subtract the two corresponding axis values and add the base value as above. For i,j=1,…,m the response matrix is
     
    K_ij = 2 max(0,2(i+j)−2m−1).

Reverse the column order. K/2 is then unit triangular over the integers. Therefore the Smith factors of K are all 2, its rational rank is m, and K/2 injects all m channels already modulo 2. No frozen bilinear approximation can model this by a fixed number of separable terms as m grows. Geometrically this is the staircase half of an m×m table: the kink sits precisely on its anti-diagonal boundary, with the weight above that boundary supplied by the overshoot. The zero-versus-one-round distinctions in the recent ordinary-Aut relay work use the same structural test of whether the joint move reaches a marked boundary; this construction is an exact transfer at the level of interval dependencies, not an identification of the two dynamics.

## Genuine consecutive-prime rectangles

The source rows below are half prime gaps. Each list is a full consecutive-prime window, though the four windows in a rectangle are at different starting primes. Corner ordering is (00,10,01,11). All interior source entries agree within each rectangle; all comparison signs before the apex agree, including ties. At the apex just the joint move changes sign.

| Number of half-gaps | Four starting primes | Signed comparisons at first meeting | Mixed output |
|--:|:--|:--|--:|
| 3 | 193, 3547, 67, 139 | 4, 1, 1, -2 | 4 |
| 4 | 2221, 2647, 25981, 4957 | -5, -2, -2, 1 | 2 |
| 5 | 6803, 23041, 10433, 60901 | -6, -2, -3, 1 | 2 |
| 6 | 443851, 183487, 514621, 748807 | -4, -1, -1, 2 | 4 |

The certified prime lists are stored below so the test needs neither search nor a prime oracle. The first case compares half-gap vectors (2,1,6), (5,1,6), (2,1,3), (5,1,3): each single endpoint move gives apex 1, but the combined move gives apex 2. This certifies genuine prime adjacency for the four finite windows, not arbitrary prime realizability of the full-rank family. None of the windows is anchored at prime 2. The actual leading-one conjecture would require a bound excluding such first joint crossings at that anchor, or bounding their downstream effect. The old frozen-census flexibility, these local prime witnesses, and the global prime-2 wall are different assertions.

```js
const W=[[[193,197,199,211],[3547,3557,3559,3571],[67,71,73,79],[139,149,151,157]],[[2221,2237,2239,2243,2251],[2647,2657,2659,2663,2671],[25981,25997,25999,26003,26017],[4957,4967,4969,4973,4987]],[[6803,6823,6827,6829,6833,6841],[23041,23053,23057,23059,23063,23071],[10433,10453,10457,10459,10463,10477],[60901,60913,60917,60919,60923,60937]],[[443851,443867,443869,443873,443879,443881,443893],[183487,183497,183499,183503,183509,183511,183523],[514621,514637,514639,514643,514649,514651,514669],[748807,748817,748819,748823,748829,748831,748849]]];
function isPrime(x){if(x<2)return false;for(let k=2;k*k<=x;k++)if(x%k===0)return false;return true;}
function chart(x){let rows=[];while(x.length>1){let d=x.slice(1).map((v,i)=>v-x[i]);rows.push(d);x=d.map(Math.abs);}return rows;}
for(const lists of W){
 const A=lists.map(P=>{
  for(let k=P[0],j=0;k<=P.at(-1);k++)if(isPrime(k)&&P[j++]!==k)throw Error("prime window");
  if(!P.every(isPrime))throw Error("composite");
  return P.slice(1).map((v,i)=>(v-P[i])/2);
 });
 const n=A[0].length;
 if(A.some(x=>x.slice(1,-1).join()!=A[0].slice(1,-1).join())||
 A[0][0]!==A[2][0]||A[1][0]!==A[3][0]||A[0][n-1]!==A[1][n-1]||A[2][n-1]!==A[3][n-1])throw Error("rectangle");
 const C=A.map(chart),s=C[0].slice(0,-1).flat().map(Math.sign).join();
 if(C.some(x=>x.slice(0,-1).flat().map(Math.sign).join()!==s))throw Error("early change");
 const v=C.map(x=>x.at(-1)[0]), sign=Math.sign(v[0]);
 if(!sign||v[1]*sign<=0||v[2]*sign<=0||v[3]*sign>=0||v[3]-v[2]-v[1]+v[0])throw Error("first crossing");
 console.log(n,v,Math.abs(v[3])-Math.abs(v[2])-Math.abs(v[1])+Math.abs(v[0]));
}
```
