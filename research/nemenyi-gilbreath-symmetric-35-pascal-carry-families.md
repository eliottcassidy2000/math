# Three Pascal carry families account for the 28 symmetric exceptions at 35

The [height-two symmetric omission census](https://github.com/eliottcassidy2000/abstract-structures/blob/272eb518c2e1df9f54c7bcb8561b031326533045/concepts/marked-path-jet-comparison/gilbreath-symmetric-height-degree-prime-gap-and-35.md) found 28 binary proper-layer words of degree 34 at width 35, and none of smaller degree. Here is their exact factorization into **8 + 4 + 16** assignments, and a related infinite family with at least three distinct optimal tables.

Set h(35)=2 and write b_j=h(j) for the proper binary layers. Pair j with 35−j for 1<=j<=17, and set v_j=(−1)^j(b_j−b_(35−j)). The top difference vanishes iff
```
sum_j v_j binom(35,j) = 2−b_0.
```
There are exactly three signed support vectors:
```
target  signed digits, positions 1 through 17
  1     + - + - + - + - + - - 0 + + - 0 0
  1     + - + - + - + - + - + - + + - 0 0
  2     0 + - 0 + + - - + 0 + + + 0 - - +
```
Each nonzero digit fixes the two binary layers. Each zero digit gives exactly one independent binary choice (both layers zero or both one). The first two vectors differ by a single Pascal carry, 2 binom(35,11)=binom(35,12): trading two units at 11 for one at 12 leaves the top difference unchanged, but uses a formerly free pair. This explains the 8-to-4 change. Enumerating just the choices left by these three supports shows that none kills the next difference. The replay finds the supports by exact signed meet-in-the-middle, then checks only the resulting 28 binary assignments for the degree-33 question.

## An infinite even-width family of tied optima

For any even k, the proper layer word (0,1,...,1) with h(k)=2 cancels the top difference: start from a constant-one table, then subtract at zero and add at k. Now take k=7^a+1 with a>=1, and put j=(k+1)/3. Then j is odd, and
```
binom(k,j)=2 binom(k,j−1).
```
The two reflected layers j−1 and k−j+1 have the same signed top-difference contribution, and either of the reflected layers j and k−j has the opposite contribution with twice the magnitude. Starting with the baseline proper word, turn off the two smaller layers and **either** of the two larger layers. Both new tables remain proper-binary, keep h(k)=2, and still cancel the top difference. We get at least three distinct symmetric tables for every such width.

All three are degree-optimal: if degree d<7^a, then in the integer Newton basis all terms have index r<7^a. In characteristic 7, binom(t+7^a,r)=binom(t,r) modulo 7 for these indices. Hence h(k) and h(1) would be congruent modulo 7, impossible for h(k)=2 and binary h(1). Thus the minimum degree is exactly 7^a=k−1 on this infinite family. This is a Pascal carry statement about abstract symmetric omission tables, not a claim of prime realization.

## Width-35 replay

```js
const k=35,C=[1n],D=[1n];
for(let j=1;j<=k;j++)C.push(C[j-1]*BigInt(k+1-j)/BigInt(j));
for(let j=1;j<k;j++)D.push(D[j-1]*BigInt(k-j)/BigInt(j));
const A=new Map();
function go(j,h,s,v,cb){if(j===h){cb(s,v);return}
 for(let u=-1;u<=1;u++)go(j+1,h,s+BigInt(u)*C[j],v.concat(u),cb);
}
go(1,9,0n,[],(s,v)=>{const a=A.get(s)||[];a.push(v);A.set(s,a);});
const R=[];
go(9,18,0n,[],(s,v)=>{
 for(const t of [1,2])for(const u of A.get(BigInt(t)-s)||[])R.push([t,u.concat(v)]);
});
const expected=[[1,[1,-1,1,-1,1,-1,1,-1,1,-1,-1,0,1,1,-1,0,0]],[1,[1,-1,1,-1,1,-1,1,-1,1,-1,1,-1,1,1,-1,0,0]],[2,[0,1,-1,0,1,1,-1,-1,1,0,1,1,1,0,-1,-1,1]]];
const canonical=x=>x.map(JSON.stringify).sort().join(";");
if(canonical(R)!==canonical(expected))throw Error("signed relation census");
let count=0,degree33=0,weights=[];
for(const [t,v] of R){
 const b=Array(35).fill(0);b[0]=2-t;const zero=[];
 for(let j=1;j<=17;j++){
  const a=(j%2?-1:1)*v[j-1];
  if(a===1)b[j]=1;else if(a===-1)b[35-j]=1;else zero.push(j);
 }
 weights.push(2**zero.length);
 for(let m=0;m<(1<<zero.length);m++){
  zero.forEach((j,i)=>b[j]=b[35-j]=m>>i&1);
  const t35=b.reduce((z,x,j)=>z+BigInt(x)*C[j]*((35-j)&1?-1n:1n),2n);
  const t34=b.reduce((z,x,j)=>z+BigInt(x)*D[j]*((34-j)&1?-1n:1n),0n);
  if(t35!==0n)throw Error("bad relation");
  count++;if(t34===0n)degree33++;
 }
}
if(count!==28||degree33||weights.sort((a,b)=>a-b).join()!=="4,8,16")throw Error("families");
```
