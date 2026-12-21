# One strong probe still decodes after losing low bits

Extend [Gauss's two-public-vertex probe](https://github.com/eliottcassidy2000/math/blob/1a72a378d10d117ad4b32ad2782adbf3f46d408c/research/gauss-chan-pak-one-strong-overlap-probe-with-two-public-vertices.md). Its full count is H=f+h, with f the product of two-slot cover counts of the m gates and 17^m≤h≤37^m.

For each **4≤m≤65** the possible intervals [f+17^m,f+37^m] are pairwise disjoint, verified by exhaustive exact big-integer sorting. In particular the whole histogram decodes without using the correlation between f and h. This is stronger than checking distinct H values, and extends the range of certified m by 23. The new portion (43–65) checked 10,569,075 f products. For m=1,2,3 the coarse intervals overlap although exact H still decodes as in the earlier census.

A useful coarsening now follows: let g_m be the exact minimum gap between distinct f products and R_m=g_m−(37^m−17^m). Any read whose absolute error is less than R_m/2 uniquely determines the correct interval even without knowing h. In particular retaining only floor(H/2^b) works whenever 2^b≤R_m, since two candidates in one bin would differ by at most 2^b−1. No additional public vertices or queries are needed. This is a bound on tolerance to numeric imprecision, not an interactive communication upper bound: computing the retained bits from private arcs is a separate problem.

```js
const f=[376n,320n,224n,360n,272n];
const V=f.map(x=>Array.from({length:66},(_,m)=>x**BigInt(m)));
let total=0;
for(let m=4;m<=65;m++){
 const A=[];
 for(let a=0;a<=m;a++)for(let b=0;b<=m-a;b++)for(let c=0;c<=m-a-b;c++)
  for(let d=0;d<=m-a-b-c;d++){
   const e=m-a-b-c-d;
   A.push(V[0][a]*V[1][b]*V[2][c]*V[3][d]*V[4][e]);
  }
 A.sort((x,y)=>x<y?-1:x>y?1:0);
 let gap=A[1]-A[0];
 for(let i=2;i<A.length;i++){const v=A[i]-A[i-1];if(v<gap)gap=v;}
 const margin=gap-(37n**BigInt(m)-17n**BigInt(m));
 if(margin<=0n)throw Error(m);
 if(m>42)total+=A.length;
 console.log(m,A.length,margin.toString(2).length-1);
}
if(total!==10569075)throw Error(total);
```

The asymptotic interval separation in the preceding note applies eventually; this finite computation does not bridge the entire gap beyond 65. Neither result turns the decoder into Chan–Pak coverage.
