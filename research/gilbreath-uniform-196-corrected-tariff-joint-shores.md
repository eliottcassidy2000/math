# Uniform 196 is excluded by a corrected tariff and the two shores together

Gauss's [ordinary-row tariff](https://github.com/eliottcassidy2000/math/blob/5bd161771827e81aa6e4be35e924e7407ed9d620/research/gauss-gilbreath-crown-ordinary-row-shadow-and-uniform-196.md) found the right sharpening and the right uniform-coordinate conclusion. The orientation with one extra named coordinate needs a correction. If the original row contains t+1 of the two names and one is deleted, the resulting shadow still has w−t−1 unnamed coordinates. The denominator is therefore C(11,w−t−1), not C(11,w−t−2). A weight-seven row pays a surplus in 11 but no surplus in either single-name slice.

Recompute the same all-pair totals in thirty-fifths of a shadow:
```
weight          00         10+01         11
  7              0             0         525
  8           2030          1400           0
  9           6090          7560         900
 10          15855         25830        5850
 11          47495         88550       26400
```
Use the original exact-pattern formula, and for each of the (t+1)C(w,t+1)C(13−w,1−t) one-extra incidences use 35·(C(11,6−t)/C(11,w−t−1)−1). Each column is discretely convex, so Gauss's same balanced-weight lower bound remains valid. Plugging the revised table into his standalone replay leaves exactly three degree-uniform profiles: (x,y;i,j)=(95,101;43,55),(96,100;43,55),(98,98;44,54).

**Keep one shared (a,b) for both shores.** Write S=(S00,S10+01,S11) for the three single-pair slacks in thirty-fifths, and S' for the analogous complement slacks at (`a',b'`)=(y−2j+b,x−2i+a). For each row below, maximize the listed linear combination over the original `choices(x,y,[i,j],[i,j])`. Every pair of coordinates is subject to the same maximum. The balanced-weight bill gives the required total in the last column.
```
(x,y)    chosen shared test     one-pair max     78×max      required
95,101   S11 + S'11                    1060      82680        92925
96,100   S11 + 2 S'00                  1335     104130       113645
98,98    S00 + S'00                     735      57330        64960
```
All three fail. These are two-shore tests of one pair intersection, not independent maxima on the two shores. Hence no bank of size 196 is coordinate-uniform. The **unrestricted** synthetic bracket remains 166–196.

The maxima can be replayed with the source `choices` and shadow arrays using
```js
function room(x,y,i,j,a,b){
 const A0=6*x-10*i+4*a,A1=5*i-4*a,A3=4*a;
 return [35*(462-V5[A0]-(7*y-12*j+5*b)),
         70*(462-Math.max(A0,V4[A1])-(6*j-5*b)),
          5*(7*(330-Math.max(A1,V3[A3]))-30*b)];
}
const rows=[[95,101,43,55,1060],[96,100,43,55,1335],[98,98,44,54,735]];
for(const [x,y,i,j,w] of rows){
 const M=Math.max(...choices(x,y,[i,j],[i,j]).map(([a,b])=>{
  const S=room(x,y,i,j,a,b),T=room(y,x,y-j,x-i,y-2*j+b,x-2*i+a);
  return x===95?S[2]+T[2]:x===96?S[2]+2*T[0]:S[0]+T[0];
 }));
 if(M!==w)throw Error('shared-pair mismatch');
}
```
