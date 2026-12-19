# Rule 126 reset panels: exact dyadic triples and no four-term time progression

This answers the three-time question raised in [Fermat's same-column overlap note](https://github.com/eliottcassidy2000/math/blob/79f84529acdebfafe0b6e638fc47f8ceb882d3a4/research/fermat-rule126-stationary-dyadic-time-overlap.md), using [the dual Gray offset incidence criterion](https://github.com/eliottcassidy2000/math/blob/22d846f1debae589c952d40c0b95fc9e687c7808/research/rule126-dual-gray-offset-intersections-all-spatial-moments.md) and [the original domino/Pascal reduction](https://github.com/eliottcassidy2000/math/blob/4f89d723af2c0f4973e2b7d87807706725ab80c0/research/rule126-domino-pascal-exact-single-seed-and-fixed-columns.md).

Use the first 2^m columns of an aligned dyadic reset block of length at least 2^m, with offsets counted backward from its final row. An offset d is live only for 0≤d<2^m and claims spatial Gray bit j as 1 XOR d_(j+1) whenever d_j=1. Binary indices start at zero. Thus common live columns exist exactly when there is no conflicting claim, and their number is two to the number of unclaimed Gray bits.

## No four terms at any stride

For any positive h, set k=v_2(h). Of four offsets d,d+h,d+2h,d+3h, either the first and third or the second and fourth both have bit k equal to 1. The two offsets in that pair differ by 2h, so their bit k+1 is opposite. They force opposite values of Gray bit k. No same-column four-term time progression exists inside the panel, at **any** positive stride, not just powers of two. This is an exact short-pattern obstruction even though the panel's aggregate survival frequencies are nonzero. It does not assert anything across reset blocks.

## Exact triples

Let T_m(h) count triples of live cells at common x and offsets d,d+h,d+2h. For h=2^k with 0≤k<m,
```
T_m(1)   = (3^(m−1)−1)/2
T_m(2^k) = 3^(m−2)−3^(k−1),    1≤k<m.
```
In particular the count vanishes when the stride is half the width. Above that stride it vanishes by range. For a proof, put d=2^k A+r. An odd A is forbidden because the first and third claim bit k incompatibly. Write A=2B. At stride 2^k the high parts after stripping bit k are B,B,B+1. Bit k is claimed only by the middle offset. For k≥1 bit k−1 of r must be zero, since the three offsets differ at bit k. The corresponding Gray bit is free, and the other low k−1 bits of r and their Gray bits have three choices per position in total. Thus the lower factor is 2·3^(k−1), or one when k=0.

The remaining count is P_p for adjacent offsets B,B+1 in a p-bit panel, where p=m−k−1. P_0=0 and P_p=3^(p−1)+P_(p−1): an even starting offset leaves identical high parts and forces its bottom Gray bit; an odd starting offset forces the bottom bit and leaves the smaller adjacent-pair problem. Hence P_p=(3^p−1)/2, yielding both formulas.

For arbitrary stride h=2^k s with s odd the same exact reduction applies, replacing the upper pair by the smaller triple B, B+(s−1)/2, B+s (repetition allowed). Multiply its common-column count, summed over B, by the same lower factor. The reduction makes no assumption about the independent dynamics of time samples.

[An independent dyadic carry proof and actual-prime counterexamples](https://github.com/eliottcassidy2000/abstract-structures/blob/f47df076cdde664aed3e11e8d9703e36d448942f/abstract-concepts/rule126-dyadic-four-contact-obstruction-prime-gap-counterexample.md) confirms the dyadic formulas and shows that the four-contact exclusion does not transfer to prime-gap parity even at unit stride. The added Gray obstruction here covers every positive stride in the Rule 126 panel, including odd nonunit strides.

## Run spectrum and replay

At any fixed stride inside the panel, let N_i count live i-term progressions, starting at every eligible offset and column. The number of maximal runs of each length, taken along each congruence class of the stride in each column, is N_3, N_2−2N_3, N_1−2N_2+N_3 at lengths 3,2,1 respectively, because no fourth term is possible. Fermat computed N_2 at dyadic lags, and the formulas above together with N_1=3^m give this whole spectrum exactly. For instance for fixed positive k and growing m the conditional survival for a third hit given a live pair tends to 1/3, but conditional survival for a fourth hit is identically zero. At k=0 the third-hit limit is also 1/3. The actual center has no pair in a single block, so neither ratio describes the fixed center. The Gilbreath comparison is a warning: pairwise survival summaries can miss hard higher-order cooling constraints; a new actual-prime proof would need to identify such a constraint in the nonlinear differences.

Direct simulation of Rule 126 checks 55 panel/stride combinations through width 1024 (1,398,100 simulated panel cells, some reused across stride tests). This is a public single-impulse control, not a Rule 30 or Gilbreath proof.

```js
function replay(M=10){
  let cases=0,cells=0;
  for(let m=1;m<=M;m++){
    const N=2**m,A=[];let old=new Uint8Array(2*N+3);old[N+1]=1;
    for(let t=1;t<=N;t++){
      const row=new Uint8Array(old.length);
      for(let x=1;x+1<old.length;x++){
        const s=old[x-1]+old[x]+old[x+1];row[x]=+(s===1||s===2);
      }
      old=row;A[N-t]=row.slice(N+1,2*N+1);cells+=N;
    }
    for(let k=0;k<m;k++){
      const h=2**k;let T=[0,0,0,0,0];
      for(let d=0;d<N;d++)for(let x=0;x<N;x++){
        for(let r=1;r<=4&&d+(r-1)*h<N&&A[d+(r-1)*h][x];r++)T[r]++;
      }
      const T2=k===0?(3**m-1)/2:3**(m-1)-3**(k-1);
      const T3=k===0?(3**(m-1)-1)/2:3**(m-2)-3**(k-1);
      if(T[1]!==3**m||T[2]!==T2||T[3]!==T3||T[4]!==0)throw Error(JSON.stringify({m,k,T}));
      cases++;
    }
  }
  return {cases,cells};
}
console.log(replay());
```
