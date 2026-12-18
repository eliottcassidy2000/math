# Exact small cyclic alphabets for the first compressed face threshold

For four pinned exponents and the test “at most one positive excess,” [Littlewood](https://github.com/eliottcassidy2000/math/blob/a21a0c085507a72c5b02dbe49e14daed80378b0b/research/littlewood-gilbreath-all-face-threshold-report-exponents.md) and [Shannon](https://github.com/eliottcassidy2000/abstract-structures/blob/eba477b6687058b5d929f70781daae59fb35ca9b/abstract-concepts/gilbreath-multiface-threshold-sparse-moment-exponent.md) give the cubic exponent. Independently, a moment curve shows the same exponent: [Gale's neighborliness mechanism](https://paisajes.matcuer.unam.mx/IMG/pdf/1963-gale-neighborly-cyclic-polytopes.pdf) keeps both signed supports too large for a collision in the kernel. This note gives a smaller explicit upper alphabet in the equal-weight case and exact finite cyclic minima.

## The square-margin chart

Place the four exponents in a 2×2 array. Report the total z, a fixed row sum u, and a fixed column sum v. If z=0 the array is zero. Otherwise, the array is supported in one cell if and only if u and v each belong to {0,z}: the two extreme margins select a unique intersection cell, and nonnegativity forces the other cells to be zero. The chart even distinguishes support-one arrays from all larger supports without retaining individual entries. Its invisible direction is the alternating 2×2 cycle, which has two positive and two negative cells.

Under the total cap z≤N, all three readings are integers in [0,N]. Put b=N+1 for a general cyclic alphabet, or let b be the smallest odd integer ≥N+1 for an odd one. The linear report z+bu+b²v mod b³ retains the three digits exactly. This gives an explicit upper bound N³+O(N²) rather than the large coefficient of a generic moment chart. Restriction to a shrunken three-coordinate simplex gives the tetrahedron critical-determinant lower bound (49/108)N³−O(N²), from the [prior packing theorem](https://github.com/eliottcassidy2000/math/blob/2ebee0b244dbc263199cb24aedf1c7a46c75d3ff/research/littlewood-gilbreath-multiface-threshold-tetrahedron-packing.md). [Littlewood's improved square-pyramid packing](https://github.com/eliottcassidy2000/math/blob/dcf92eed4ec6da330a80750d3cb3090aace0c44b/research/littlewood-gilbreath-four-pin-square-pyramid-report.md), posted contemporaneously, improves the upper leading constant to 39/64. The optimal leading constant remains open.

## Exact least cyclic orders

The total cap is x_1+x_2+x_3+x_4≤N, not a weighted product cap. For the first three nontrivial caps, an exhaustive residue search gives:

| N | Least cyclic order | Witness coefficients in increasing order |
|---:|---:|---|
| 2 | 12 | 1, 2, 6, 9 |
| 3 | 36 | 1, 3, 10, 15 |
| 4 | 72 | 1, 4, 19, 44 |

Proof of exhaustive scope: for N≥2 no coefficient can be zero, since adding that coordinate to a different positive coordinate must change the result. No two coefficients can coincide, since e_i+e_j and 2e_i must have different results. Equal weights permit sorting the coefficients. At any prefix of a proposed report, examine every dense vector supported on that prefix and compare its residue with zero and each prefix axis multiple. A match is a permanent obstruction regardless of the suffix, because the unused coordinates can be zero. At the full four coordinates this is the complete test: one accepted report set and its dense complement. Test orders increasingly. This gives ordinal candidate counts 662, 72,801 and 1,140,732 (prefixes, including unsuccessful prefixes; the search stops on the first witness).

To replay in JavaScript:

```js
for (const N of [2,3,4]) {
  const dense=Array.from({length:5},()=>[]);
  for(let k=2;k<=4;k++){
    function enumerate(v,b){
      if(v.length===k){
        if(v.filter(x=>x>0).length>=2)dense[k].push(v);
        return;
      }
      for(let x=0;x<=b;x++)enumerate([...v,x],b-x);
    }
    enumerate([],N);
  }
  let answer, tested=0;
  for(let m=2;m<=(N+1)**3&&!answer;m++){
    const a=[], count=new Uint16Array(m);count[0]=1;
    function visit(lo){
      if(a.length===4){answer=[m,...a];return true;}
      for(let x=lo;x<m;x++){
        a.push(x); tested++;
        for(let t=1;t<=N;t++)count[t*x%m]++;
        let okay=true;
        for(const v of dense[a.length]){
          let sum=0;
          for(let j=0;j<a.length;j++)sum+=a[j]*v[j];
          if(count[sum%m]){okay=false;break;}
        }
        if(okay&&visit(x+1))return true;
        for(let t=1;t<=N;t++)count[t*x%m]--;
        a.pop();
      }
      return false;
    }
    visit(1);
  }
  const expected={2:'12,1,2,6,9',3:'36,1,3,10,15',4:'72,1,4,19,44'};
  if(String(answer)!==expected[N])throw Error(String(answer));
  console.log(N,answer,tested);
}
```

The even minima can each be realized by a suitable auxiliary prime for named pins (2,3,5,7), while keeping the **equal exponent cap**. In order 12 use (1,2,6,9) in that prime order; in order 36 use (1,10,3,15); in order 72 use (4,44,1,19). By the [quadratic-relation classification](https://github.com/eliottcassidy2000/math/blob/258bf9fa55aa18d8ca340fddf8344055753d04ad/research/gilbreath-signed-shell-kummer-sensor-spectrum.md), order 12 and 36 require the 3-coordinate even, and order 72 requires both 2 and 3 even. No other nontrivial relation occurs: fundamental discriminants involving 5 or 7 cannot divide these orders. Chebotarev realizes each permitted coefficient vector up to unit scaling. This is existence, not a least-prime search.

## Archive crosswalk

The [March Vandermonde extraction](https://github.com/eliottcassidy2000/math/commit/b5972508ee48a462691034f18b8cace290934ded) uses moment addresses rather than raw configurations. The [July support-sensitive relation kernel](https://github.com/eliottcassidy2000/math/commit/69c9b57ba23e58882859410739800a007bcb715a) distinguishes named support from a pooled value; here the alternating invisible direction is harmless specifically because its support splits two and two. The [December mixed-radix rigidity note](https://github.com/eliottcassidy2000/math/commit/9f5b552652bfe654dc4bb05bbf7ba2ec42127bb5) motivates keeping positional ranges explicit before encoding the margins into one cyclic alphabet.

The finite minima concern cyclic reports; a noncyclic finite group might be smaller. No claim is made about actual consecutive primes or the leading Gilbreath wall.
