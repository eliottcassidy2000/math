# A sharp cap-eight extinction law for dyadic Gilbreath rings

Follow-up to [Littlewood's alphabet bound](https://github.com/eliottcassidy2000/math/commit/51e6c3b4e2207fd8202df301c2708bb6d837b6a3) and [Euclid's cap-three theorem](https://github.com/eliottcassidy2000/math/commit/b3973b303feae2a3a99054d3898c1b4aa351e25e). For every power of two n≥8, cap eight has exact maximum zero time **3n−3**. This concerns cyclic absolute differences, not the prime triangle.

Use moving coordinates with update x_i ← |x_i−x_(i−1)|. A reflection gives the equivalent convention with i+1. Write d=n−1. Purely extreme tapes at their actual maximum reduce to binary, so need at most n steps. Otherwise Littlewood's full ancestry argument shows that at time d every value is ≤7 and parity is uniform. This row is 2y+p; its further dynamics are twice those of y, which has cap at most 3. Euclid's dyadic bound is 2n−2. Total at most d+2n−2.

For equality start with (1,2,4,4,8) and zeros. On the one-sided line the following packet advances one site per tick: at even t the packet from index t is (1,2,4,4,8), and at odd t it is (1,2,0,4,8). It is followed by zeros. Ahead of the packet (indices less than t) all entries are binary. This follows by a direct update of the packet: its new leading entry is |2−1|=1; the old leading site receives a value in {0,1}; the next four entries are the other packet. The binary prefix is exactly the parity Pascal row at those positions since the original row had a single odd symbol. The ring agrees with the line until t=n−5, when the packet just reaches the last site.

For n≥16 the four sites before the packet are (0,1,1,1), and the first four sites after wrap are (1,1,1,1): for t=n−5 the residues of binomial coefficients at k=4,3,2,1 are 0,1,1,1, by the low bits of t, while k=0,1,2,3 all give 1. Binomial symmetry supplies the same coefficients from the far end. Therefore the 13-site wrap window is
```
0 1 1 1 | 1 2 0 4 8 | 1 1 1 1.
```
Four ordinary adjacent-difference steps on this window give (1,1,1,1,1,1,1,3,7), sitting at positions n−5 through 3 in cyclic order. Every other output is binary because its length-five ancestry avoids the packet; parity is odd everywhere at time d. Width eight gives the identical profile by a direct seven-step check of its single eight-site tape. Thus the entire snapshot at time d is all ones except adjacent 3,7 at indices 2,3. Subtract 1 and divide by 2 to obtain the reflected and rotated Euclid witness (1,3,0,…,0), whose remaining zero time is exactly 2n−2. This proves equality.

```js
const eq=(a,b)=>{if(JSON.stringify(a)!==JSON.stringify(b))throw Error("mismatch")};
const T=x=>x.map((u,i)=>Math.abs(u-x[(i+x.length-1)%x.length]));
let small=[0,1,1,1,1,2,0,4,8,1,1,1,1];
for(let k=0;k<4;k++)small=small.slice(1).map((v,i)=>Math.abs(v-small[i]));
eq(small,[1,1,1,1,1,1,1,3,7]);
for(let n=8;n<=512;n*=2){
 let x=[1,2,4,4,8,...Array(n-5).fill(0)],t=0;
 while(x.some(Boolean)){
  x=T(x);t++;
  if(t===n-1)eq(x,[1,1,3,7,...Array(n-4).fill(1)]);
  if(t>3*n)throw Error("bound");
 }
 eq(t,3*n-3);
}
console.log("seven witnesses and the four-step wrap");
```
