# A 3617 overlapping minimum needs at least three invading cosets

Take the equal-ratio width-eight prefix and its unique disjoint 451-step minimum, as in the [original calculation](https://github.com/eliottcassidy2000/math/blob/1016206065fbb6a3594bc91590e5e0876d7e1612/research/gilbreath-full-continuations-multiplicative-tiling-exact-minimum-helly.md). The [one-invader obstruction](https://github.com/eliottcassidy2000/math/blob/da8e88da3e3741f7fc132954a511b5071cda776d/research/gilbreath-3617-minimum-overlap-needs-two-new-step-cosets.md) extends to two: any different 451-step minimum, even allowing overlaps, must draw from at least **three different cosets outside the reference coset**.

Restore the dropped prefix-only tile, making 452 steps. In the normalized coordinates of the one-invader test, let R be the set of omitted reference coordinates. It omits 0. If the two invading colors are i,j, translate their two step indicators U,V by their shifts in clean output color 0. In that color exact coverage says R=U+V as indicator functions on Z/452. In clean colors 4 and 5 the same equality holds with translations
```
R = X^a U + X^c V = X^b U + X^d V,
(a,b)=(d_4(i)−d_0(i),d_5(i)−d_0(i)),
(c,d)=(d_4(j)−d_0(j),d_5(j)−d_0(j)).
```
Here X denotes a single cyclic shift. The clean colors exist because the prefix has no entry there outside the restored tile. All other prefix colors have at most three such extra addresses.

At a character of order divisible by 113, consider the determinant
```
(X^a−1)(X^d−1) − (X^c−1)(X^b−1)
= X^(a+d) − X^a − X^d − X^(c+b) + X^c + X^b.
```
For 20 of the 21 pairs this is nonzero at every such character. The exact check below uses sparse coefficients: a character value is the product of a primitive 113th root and a root of order 1,2,4. The six signed terms have at most six distinct exponents mod 113, so the only way to vanish is for the coefficient in each mod-113 slot to vanish (the minimal polynomial of the primitive 113th root over Q(i) is still 1+…+T^112). Checking one primitive choice for each order suffices by conjugacy.

Thus the Fourier supports of R,U,V are on characters of order dividing four. They are periodic modulo four, so a gap in any output color would repeat at 113 addresses, too many for the prefix exceptions. All output colors are therefore completely covered, and because their total incidence count is exactly the wheel size, the restored family is a perfect tiling. The perfect tiling classification in the original note forces one coset, and the restored tile fixes it to the reference coset, eliminating both invaders.

The exceptional pair is (i,j)=(2,4): the two shift differences coincide, namely (443,187). In this case R=X^443 R, and gcd(443,452)=1, forcing R empty or full. Full is impossible since the restored reference step at 0 is present, so this pair also cannot invade.

Exact determinant replay:
```js
const D=[[0,0,0],[257,450,196],[7,450,194],[261,448,194],
 [5,448,192],[3,253,192],[3,3,449],[1,257,199]];
const mod=(x,m)=>(x%m+m)%m;
let failures=[];
for(let i=1;i<8;i++)for(let j=i+1;j<8;j++){
 const [a,b]=D[i].slice(1).map(x=>x-D[i][0]);
 const [c,d]=D[j].slice(1).map(x=>x-D[j][0]);
 for(const k of [1,2,4]){
  const C=Array.from({length:113},()=>[0,0]);
  for(const [r,s] of [[a+d,1],[a,-1],[d,-1],[c+b,-1],[c,1],[b,1]]){
   const v=mod(r,k), Q=C[mod(r,113)];
   if(k===4)Q[v%2]+=s*(v>=2?-1:1);
   else Q[0]+=s*(v===1?-1:1);
  }
  if(C.every(([r,s])=>!r&&!s))failures.push([i,j,k]);
 }
}
if(JSON.stringify(failures)!=="[[2,4,1],[2,4,2],[2,4,4]]")throw Error(failures);
```

With three invading colors there are only two exact difference equations, so this determinant argument alone does not settle uniqueness. This is a synthetic wheel result.
