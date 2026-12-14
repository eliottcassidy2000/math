# A height-five prime template whose orange route turns arbitrarily often

**Exact integer and prime-wheel theorem.** The single marked half-gap 5 in the asymmetric ramp
```
…, 7, 6, 5, 4 | 5 | 1, 2, 3, 4, …
```
feeds height 3 to supports extending arbitrarily far on **both** sides. It can do this with arbitrarily many changes of direction, spending exactly 2 in total. Every finite packet is globally admissible for consecutive primes (consecutive realization is conditional on Dickson). A depth-four example is unconditional. This is a positional obstruction to a local wheel-only exclusion of the height-five tier, not a counterexample at the prime-3 wall.

The atlas input is the [two marked figurate axes](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/figurate-four-zero-grid-curried-gilbreath-carry.md), together with [the order-residue toll budget](https://github.com/eliottcassidy2000/abstract-structures/blob/d326a42a28101cfa687ecb8b177b8125ced825f2/cards/marked-ray-escape/gilbreath-boundary-residue-rise-budget.md). The arithmetic starts from [the fixed-seed one-sided ramp](https://github.com/eliottcassidy2000/math/blob/881ee422/research/gilbreath_terminal_minimum_fixed_seed_triangular_ramp_20261214.md) and [Ramanujan's simultaneous discriminant test](https://github.com/eliottcassidy2000/math/blob/0325b82477402c7ebef9c4cd50a150b3e72b20ba/research/ramanujan_gilbreath_two_sided_triangular_ramp_admissibility.md). The orientation task is to find two *different* boundary rays whose common quadrant has a closed integer rule, not just its parity.

## Exact mixed-interval grid

Let A(i,j) be the apex of the support consisting of the marked 5, i entries on its left and j on its right. The untwisted ramp on the right has driver differences 1,1,0,0,... down its first edge, so A(0,0)=5, A(0,1)=4 and A(0,j)=3 for j≥2, always owned by the marked seed. The left ramp drives with 4,1,0,0,..., so A(1,0)=1 and A(i,0)=0 for i≥2. Thus A(1,1)=|4−1|=3 and uses the right parent with height 4. All A(i,1)=3 for i≥1 and have the same marked provenance, because their left-axis competitor is zero.

On i,j≥1 the only heights are 0 and 3. Indeed after the corner, the recurrence
```
A(i,j)=|A(i−1,j)−A(i,j−1)|
```
only sees multiples of 3 from {0,3}. Every positive one inherits the marked provenance (one parent is 3, the other zero), and in particular every later sibling toll is zero. The top edge j≥2 and the first column j=1 both carry ones after dividing by 3, so Pascal gives
```
A(i,j) = 3 × (binom(i+j−1,i) mod 2),       i,j≥1.
```
Equivalently, the positive cells are exactly i & (j−1)=0. In particular i=j=2^k is always positive: the witness is centered, even as both distances grow.

The address controls the actual route, not merely the value. Set a=i and b=j−1 in the interior; when a,b>0 and their bit supports are disjoint, the positive parent is found by decrementing the coordinate with the smaller least-set-bit index. Subtracting one from the other would fill all lower bits with ones and meet the former's least set bit; subtracting from the smaller has no such overlap. For k≥1 take a with bits 0,2,...,2k and b with bits 1,3,...,2k+1. The backward route then has alternating runs of lengths 1,2,4,...,2^(2k), until one coordinate becomes zero: each run clears the least active bit of its coordinate, and any intermediate decrement has an even lower bit on that same coordinate. These are forced larger-parent steps at height 3. Together with the two unit tolls to enter the mixed grid, this proves unbounded turning for a fixed initial height.

## Every finite two-wing template passes every prime

With the prime immediately before the marked half-gap at n, the proposed prime sites are
```
n − j(j+7)  (j≥0 on the left),       n+10 + j(j+1)  (j≥0 on the right).
```
Their shared translation phase needs two quadratic polynomials to avoid zero. For an odd prime p the discriminants are 49+4n and −39−4n, with constant sum 10. It is sufficient to make both nonzero nonsquares. For p not dividing 10, with χ the quadratic character, the number of ordered nonzero nonsquare pairs with sum 10 is (p−2+2χ(10)−χ(−1))/4. This follows by multiplying the indicators on x≠0,10, summing the two linear characters (each −χ(10)) and the quadratic character χ(x(10−x)) (sum −χ(−1)). In particular the count is positive for p≥7, and for p=3 the pair (2,2) works. At p=5 the sum is zero and (2,3) works. At 2 all offsets are even and choose n odd. This argument works for the full residue sets of both infinite quadratic rays, hence for every finite two-wing truncation.

For a fixed finite packet impose composite positions between the selected slots with distinct auxiliary primes larger than the span. As usual those auxiliary congruences cannot kill a selected prime form, and at other primes the progression slope is invertible and the preceding admissibility applies. [Dickson in the admissible linear forms formulation](https://arxiv.org/abs/1405.2593) then gives infinitely many consecutive-prime realizations for each such packet; it is not used for the exact integer statement or for the following finite witness. The [anchored height-five obstruction](https://github.com/eliottcassidy2000/math/blob/a478293dbbd1c48ce5a2eded15a15adc7e6cdd8e/research/gilbreath_small_origins_mod_three_and_last_charge_blackout_20261214.md) needs the actual prefix from prime 3 and is consistent with every example here.

## Exact actual witness and replay

The consecutive primes 10303, 10313, 10321, 10331, 10333, 10337 have half-gaps (5,4,5,1,2), with the **central** 5 marked. The mixed apex at (2,2) has height 3 and the marked origin grows right, left, left, right. Original top heights do not tell these two fives apart. Trial division checks every integer of the interval; the marked recurrence proves the crossing.

```js
const prime=n=>n>1&&Array.from({length:Math.max(0,Math.floor(Math.sqrt(n))-1)},(_,i)=>i+2).every(x=>n%x!==0);
const P=[];for(let n=10303;n<=10337;n++)if(prime(n))P.push(n);
if(String(P)!=="10303,10313,10321,10331,10333,10337")throw Error("primality");
const G=P.slice(1).map((p,i)=>(p-P[i])/2);
let row=G.map((h,i)=>[h,i]);
while(row.length>1)row=row.slice(1).map(([h,j],i)=>{
 const [g,k]=row[i];return [Math.abs(h-g),h===g?-1:h>g?j:k];
});
if(String(row[0])!=="3,2")throw Error("marked seed");
const A=Array.from({length:257},()=>new Uint8Array(257));
for(let i=0;i<=256;i++)for(let j=0;j<=256;j++){
 A[i][j]=i*j?Math.abs(A[i-1][j]-A[i][j-1]):!i?[5,4,3][Math.min(j,2)]:i===1?1:0;
 if(i*j&&A[i][j]!==(((i&(j-1))===0)?3:0))throw Error([i,j]);
}
for(let p=3;p<300;p+=2)if(prime(p)){
 const S=new Set(Array.from({length:p},(_,j)=>j*j%p));
 if(!Array.from({length:p},(_,n)=>n).some(n=>!S.has((49+4*n)%p)&&!S.has(((-39-4*n)%p+p)%p)))throw Error(p);
}
```
