# Five parts are the first failure of the triangle/edge/degree-score readout

Extends [Hadamard's fixed-density tripartite comparison](https://github.com/eliottcassidy2000/math/commit/ce6a914cca89fc73cb85d13e7d94fab54c90e2b2) for Erdős #1033 versus #600. Let the observations of a complete multipartite graph be its order n, its edge count m, its triangle count t and its maximum ambient degree sum S on a triangle. These determine the largest book for three or four parts. For five parts they do not, even at identical observations above Mantel's threshold.

## Why four still works

For ascending part sizes a_i, m=e_2(a), t=e_3(a), S=3n−(a_1+a_2+a_3), and the largest book is n−(a_1+a_2). With three parts the elementary symmetric polynomials already reconstruct the sizes. With four, S=2n+a_4 determines the largest part z. After removing it, the remaining cubic coefficients are

    e'_1=n−z, e'_2=m−z(n−z), e'_3=t−z e'_2.

The three roots determine the remaining parts including repeats. This proves determinacy at four without assuming distinct part sizes.

## Five: a product equality glues two different degree charts

Split the smallest three parts from the top two. Let their sums be L,H, let A and C be the smallest triple's pair sum and product, and let B be the top pair's product. One reads L=3n−S and H=n−L. The other two observations are

    m = A+B+LH,
    t = C+H A+L B.

At fixed n,m,S, the triangle count therefore fixes exactly C+(H−L)A, equivalently the product of the three smallest parts after shifting each by H−L. So one can seek equal sum/equal shifted product triples, and pay the difference in A by the opposite change in B. This is a proof-producing two-block construction rather than just a collision search.

Use low triples (1,4,5) and (2,2,6), both with L=10. Take high pairs (6,8) and (7,7), both with H=14. The shifted triple products agree: 5·8·9=6·6·10=360. The pair sums A are 29 and 28, and the high products B are 48 and 49. The resulting observations are

    parts             n     m     t     S    largest book    K4 count
    (1,4,5,6,8)       24    217   906   62           19         1672
    (2,2,6,7,7)       24    217   906   62           20         1708

Every edge lies in a triangle; 217>24²/4. The K4 count is H C+B A and does distinguish the two charts. Scaling preserves the collision and gives an arbitrarily large book difference. Adding equally sized further parts, each at least as large as the old largest, preserves the coincidence of all four readings and the book difference (elementary symmetric convolution for m,t, and the same three smallest parts for S). Thus five is the exact part-count threshold, not an isolated failure.

## Exact finite replay of the first order for five positive parts

The following checks the 769 sorted five-part compositions of orders at most 23 and finds no collision of this kind. The upper witness and the part-count threshold above do not depend on the replay.

```js
let cnt=0;
for(let n=5;n<24;n++){
  let seen=new Map;
  function scan(a,left,min){
    let k=5-a.length;
    if(k===1){
      if(left<min)return;
      const p=[...a,left];
      let x=0,y=0,z=0;
      for(const v of p){z+=y*v;y+=x*v;x+=v}
      const key=[y,z,3*n-p[0]-p[1]-p[2]].join(':');
      const book=n-p[0]-p[1];
      if(seen.has(key)&&seen.get(key)!==book)throw Error([n,p,key]);
      seen.set(key,book); cnt++;
    } else for(let i=min;i<=Math.floor(left/k);i++)scan([...a,i],left-i,i);
  }
  scan([],n,1);
}
if(cnt!==769)throw Error(cnt);
```

This separates two summaries in dense triangle-covered graphs; it does not address the sparse fixed-cap gap or ratio of #600.
