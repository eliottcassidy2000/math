# Rectangular moment blocks strengthen the binary character spill bound

In the [bent second-digit calculation](https://github.com/eliottcassidy2000/math/blob/33725e13dfdb45de81d0d03876c538d4f1f01710/research/scalar-character-bent-second-digit-spill-moment-rank.md), let m be the number of quadratic pairs, q their parity, and S the places where q=0 but the lift u=f/4 is 2 mod 4. The spill indicator has degree ≤6 with fixed top part equal to the sum of products of three entire pairs. Keeping all degrees of moment rows, not just equal degrees on both sides, gives stronger lower bounds:
```
rank        6   8   10   12    14    16
|S| at least 1  10   66  364  1820  8568
```
The first two were already sharp. No sharpness is claimed at higher ranks.

## Why the ranks add

Put d=m−3. Use every monomial of degree 0,…,2d as an evaluation row on S. The block with row degree i and column degree j vanishes for i+j<2d, since a full-degree monomial is needed to have odd sum over the cube. For i+j=2d the block A_i is fixed: entry 1 iff the two selected supports are disjoint and their complement is three whole pairs. Blocks with larger total degree can depend on the lift, but cannot lower the rank below the sum of the ranks of the opposite-degree blocks. To see this, order columns by decreasing degree, pick an invertible minor independently in each diagonal block of the resulting block-triangular matrix, then put these minors together. Therefore |S|≥rank Gram≥rank A_d + 2∑_(i<d) rank A_i.

## Exact rectangular ranks

Suppose i≤d. Group rows by the s pairs split between selected and unselected coordinates, and by the orientation of those choices. A nonzero column has opposite orientations on the same split pairs. Of the remaining N=m−s pairs, the row uses k=(i−s)/2 whole pairs and the column uses N−k−3 whole pairs disjoint from them. Complementing columns leaves the inclusion matrix from k-subsets to (k+3)-subsets. Since i≤d, Wilson's hypotheses hold. Its [diagonal form](https://www.sciencedirect.com/science/article/pii/S0195669813800467/pdf#page=2) contributes binom(k+3−t,3) with multiplicity binom(N,t)−binom(N,t−1). The coefficient is odd iff k−t is divisible by four. Multiply by 2^s binom(m,s) and sum over s ≡ i mod 2. This proves the following exact computation.

The key is that the rectangular blocks give independent constraints in a single Gram matrix. The proof does not presume separate restrictions can be optimized independently, and does not make a claim about the projective Lean lift.

```js
const choose=(n,k)=>{if(k<0||k>n)return 0n;let z=1n;for(let i=1;i<=k;i++)z=z*BigInt(n-i+1)/BigInt(i);return z;};
function R(m,i){let z=0n;for(let s=i%2;s<=i;s+=2){const k=(i-s)/2,N=m-s;let a=0n;for(let t=k;t>=0;t-=4)a+=choose(N,t)-choose(N,t-1);z+=choose(m,s)*2n**BigInt(s)*a;}return z;}
const bound=m=>R(m,m-3)+2n*Array.from({length:m-3},(_,i)=>R(m,i)).reduce((a,b)=>a+b,0n);
const out=Array.from({length:6},(_,i)=>String(bound(i+3)));
if(out.join()!=="1,10,66,364,1820,8568")throw Error("bound");
function pc(n){let a=0;for(;n;n&=n-1)a++;return a;}
for(let m=3;m<=6;m++)for(let i=0;i<=m-3;i++){
 const full=(1<<(2*m))-1,pool=Array.from({length:full+1},(_,z)=>z);
 const I=pool.filter(z=>pc(z)===i),J=pool.filter(z=>pc(z)===2*(m-3)-i),B=new Map();
 for(const x of I){let row=0n;
 for(let j=0;j<J.length;j++){const y=J[j];if(x&y)continue;const z=full^(x|y);if(((z^(z>>1))& (full/3))===0)row|=1n<<BigInt(j);}
 while(row){const k=row&-row;if(B.has(k))row^=B.get(k);else{B.set(k,row);break;}}
 }
 if(BigInt(B.size)!==R(m,i))throw Error("rank");
}
console.log(out);
```
