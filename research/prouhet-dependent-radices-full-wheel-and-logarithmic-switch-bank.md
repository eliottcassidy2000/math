# Joint digit moments admit every residue of the forced wheel, even at base primes

Fix b≥2, radices b^a with a in a finite nonempty set A, and preserve every colored positional moment through order k−1. Put V(z)=lcm_(a∈A)(z^a−1). For **every finite modulus q**, including primes dividing b, a single joint moment fiber contains a selected family with exactly one integer in each residue of a full coset modulo gcd(q,V(b)^k).

This extends the [coprime-wheel construction](https://github.com/eliottcassidy2000/math/blob/555f1fa0f0ed49af9268a6b97ef43aed517336a0/research/heraclitus-prouhet-any-dependent-radices-exact-forced-wheel.md). It also reduces the number of copies for the prime-to-base part from linear in its effective size to logarithmic. The construction selects a family inside a fiber; it does not assert the whole fiber is uniformly distributed.

## Coprime part: place weights instead of unary copies

For a modulus q₀ coprime to b, the linked construction supplies one binary switch with jump Δ satisfying gcd(q₀,Δ)=g=gcd(q₀,V(b)^k). At a translation by s base-b positions the jump is b^s Δ. Take translations congruent to i modulo ord_(q₀)(b) to implement b^i Δ. For joint moments also require shifts divisible by every a if the same switch is copied without changing its phase. One can remove that extra requirement here: the switch has equal colored moments **in each phase** and at most one occupied position in each large-radix group. Translating its whole padded block by an arbitrary s changes the internal phase r to (r+s) mod a, and translates the large-radix digit indices in that phase by floor((r+s)/a). Equality of the old phase moments implies equality after that translation by the binomial identity. Leave at least max A guard zeros between copies so no group is shared, even when boundaries are not aligned.

Let M=q₀/g. For i=0,…,ceil(log_b M)−1 use b−1 disjoint binary copies at the phase for b^i Δ. Select exactly d_i switches from the i-th batch in a fixed order to encode the base-b digits of j∈[0,M). (Use no copies for M=1.) Then the wheel differences are jΔ and are all distinct modulo q₀. For b=2 this uses exactly ceil(log₂ M) copies, necessary for any binary-copy library to realize M different results. A common fixed suffix can remain untouched.

## Base-prime part: trade a whole low block, not one digit at a time

Write q=q_b q₀, where q_b is the full part supported on primes dividing b. Let C=q_b. If C=1 skip this step. Choose a block length L divisible by all a, with b^L≥C and q_b|b^L. Define C distinct base-b blocks W₀,…,W_(C−1) by padding the values 0,…,C−1 to L digits. Form C^k block positions, partitioned into C colors by the base-C digit sum of the position modulo C. The equal-power-sum property through order k−1 follows by the same product-of-characters calculation as in the linked construction. Within each color, put copies of a single block W_j, using each block for one color. Permuting the assignment of blocks to colors does not change any colored positional moment in any radix b^a: an internal digit at position r in a block occupies index r+(L/a)t in block position t, and its moment sum over the color class is independent of that color. Summing over internal digits and all blocks gives the result, including digit zero if one uses a common fixed length. A common high leading digit can be added outside the blocks to ensure that length for actual expansions.

Block position zero lies in color zero. Put W_j there by the cyclic assignment of block labels starting at j. Because all higher blocks are multiples of b^L, the resulting low bank has precisely the residue j modulo q_b, while its moment profile does not vary with j. This handles nonlinear changes inside overlapping base-b^a digits by moving complete aligned blocks.

## Combine by CRT

Place the high coprime-wheel bank beyond the low bank with guard zeros, also sufficiently far up that every high word is 0 mod q_b. It can be translated to a common starting region without changing its coverage, since b is a unit mod q₀. It is independent of the choice of low word because no digit group straddles the two regions. For each fixed j (the desired low residue), the high bank fills one full coset modulo g in the q₀ wheel. The low contribution cannot change that coset: all low words have the same joint moments, so their differences are divisible by V(b)^k by the forced-divisor argument. As (q_b,V(b))=1, there are exactly q_b M combinations and they give the full required coset modulo q. Pick one representative for each as described. This construction preserves the claim even if b is composite and q_b does not equal a full power of b.

## Small exact check of the base-prime bank

For b=2, A={2,3}, q_b=4, k=2 and L=6 there are 16 blocks. For each of the four values assigned to the first position, the base-four and base-eight colored counts and first moments agree. All four low residues occur. This is the part no high shift in the coprime construction could supply.

```js
const C=4,L=6,K=C*C;
function word(j){let x=1n<<BigInt(L*K);for(let i=0;i<K;i++){const col=(i%C+Math.floor(i/C))%C;
 x+=BigInt((col+j)%C)<<BigInt(L*i);
}return x}
function sig(x,b){const h=Array.from({length:Number(b)},()=>[0,0]);for(let i=0;x;i++,x/=b){const z=h[Number(x%b)];z[0]++;z[1]+=i}return h.flat().join()}
const X=Array.from({length:C},(_,j)=>word(j));
if(X.some((x,j)=>x%4n!==BigInt(j))||[4n,8n].some(b=>new Set(X.map(x=>sig(x,b))).size!==1))throw Error("full base-prime coverage");
```

The high switch digit budget is independent of the base-prime permutation construction. Neither component contains prime weights, so this does not address the central cancellation in the Hardy–Littlewood triangle.
