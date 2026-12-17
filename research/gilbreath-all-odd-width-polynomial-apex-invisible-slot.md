# Every odd width from five has an invisible slot in the full polynomial apex

The [five-prime alias and dyadic rigidity](https://github.com/eliottcassidy2000/math/blob/12798b8a4d60a019384b4bb0a4557d288a9eaabe/research/gilbreath-full-polynomial-apex-jet-dyadic-rigidity-and-first-alias.md) can be pushed past isolated examples. **For every odd width n≥5, and any desired number of distinct shapes, there are that many strictly increasing integer shapes sharing the entire eventual translated polynomial-apex profile.** In fact they lie in one strict sign chamber and differ only at the middle site. The offsets can all be multiples of any prescribed positive integer. This is a theorem about formal shapes; a prime-tuples consequence is stated separately.

## One late sign flip is enough

Let r=n−2, an odd integer ≥3. Use ordinary forward differences Δx_i=x_(i+1)−x_i, and first choose the integer shape
```
x_i = C [binom(i+r,r−1)−binom(r,r−1)] − binom(i,r) + 3 binom(i,r+1)
       for i=0,…,r+1.
```
At any depth 1≤k≤r−1, the C term contributes C binom(i+r,r−1−k)>0. Choose C large enough that every such forward difference is positive. In particular x is strictly increasing and x_0=0. At depth r the two ordinary differences are −1 and +2. The r-fold absolute row is therefore (1,2), and its final subtraction is positive. Every comparison defining this chamber is strict.

Write E for the shift on offsets. The signed measure for the apex in this chamber is the coefficient vector of
```
(1+E)(E−1)^r.
```
It arises because the first r−1 rows did not fold signs, then only the left cell flips, making the final subtraction an addition. The coefficient at i=(r+1)/2 is zero: the signs from the two summands are opposite, and their adjacent binomial coefficients are equal. Exactly the same finite-difference vector is used for every polynomial on sufficiently translated inputs: for any polynomial with positive leading coefficient and positive degree, each local sign is decided by the nonzero first moment of the comparison, since all these comparison measures have zero mass. A constant transform is trivial and absolute differences remove a global negative sign. Thus the *whole* eventual polynomial profile forgets the middle coordinate, not merely the ordinary apex.

Scale the shape by arbitrarily large M and move just its middle site by different integer displacements. Each ordinary folded comparison changes by at most a constant (depending on r) times the displacement, while every original strict sign margin was multiplied by M. This yields as many integer offsets in the same chamber as desired; multiplying all shapes afterward by a prescribed modulus preserves the result. Equivalently the fiber contains a genuine interval in the real chamber. At n=5 this gives a generic mechanism with no zero ordinary comparison; the source's two actual prime shapes are a separate example.

## Conditional transfer to consecutive-prime shapes

For any finite subfamily scale all offsets by the primorial of primes ≤ number of required prime sites across the family. For each shape separately, assign a distinct auxiliary prime larger than its span to each omitted interior integer and impose a start residue killing that integer. These congruences do not kill a required offset, because the auxiliary primes exceed the span. At all small primes impose starts congruent to 1, since the required offsets are multiples of those primes. Use the common product of all guards as the step Q. For a guard assigned to another shape, choose a start residue avoiding the finite set of required offsets; this is possible by taking all auxiliary primes larger than the total number of sites. The resulting finitely many primitive forms Qm + b_j + x_(j,i) have no local obstruction: primes dividing Q were handled, and every other prime is larger than the number of forms. Add distinct multiples of Q to the b_j if needed to separate the blocks. The prime-tuples conjecture would give arbitrarily large m realizing the shapes as actual consecutive prime blocks. This does not claim a collision at a single physical start or a bound on the Gilbreath leading wall.

## Exact finite replay

```js
function bin(a,b){if(b<0||b>a)return 0n;let t=1n;for(let k=1;k<=b;k++)t=t*BigInt(a-k+1)/BigInt(k);return t;}
function chamber(x){
 const n=x.length;let a=x.slice(),v=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>BigInt(i===j)));
 while(a.length>1){let b=[],w=[];for(let i=0;i+1<a.length;i++){
  const d=a[i+1]-a[i];if(!d)throw Error("tie");
  const s=d>0n?1n:-1n;b.push(s*d);w.push(v[i+1].map((y,j)=>s*(y-v[i][j])));
 }a=b;v=w;}return {value:a[0],v:v[0]};
}
for(let n=5;n<=51;n+=2){
 const r=n-2,m=(r+1)/2,C=8n;
 const x=Array.from({length:n},(_,i)=>C*(bin(i+r,r-1)-bin(r,r-1))-bin(i,r)+3n*bin(i,r+1));
 const y=x.map(u=>u*2n**BigInt(r+2)), z=y.slice();z[m]+=1n;
 const a=chamber(y),b=chamber(z);
 if(a.v[m]||a.v.join()!==b.v.join()||a.value!==b.value)throw Error(n);
}
```
