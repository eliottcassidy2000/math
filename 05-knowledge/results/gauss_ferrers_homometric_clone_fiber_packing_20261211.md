# Four-way homometric packets and the exact Ferrers height slope

**Result.** For every k≥1 and integer spacing M≥1, one triple of physical two-clone responses is shared by 4^k strong Ferrers–apex tournaments of one common order. Set ℓ=12^k. Every two starting Hamiltonian counts are at least M apart, with common order at most 5ℓ+6+max(0,ceil(log₂ M)−2ℓ). At fixed spacing this is a fiber-size guarantee of order n^(log₁₂4), improving the n^(1/2) guarantee of the four-bit binary packets. This is a construction, not an upper bound or a prescribed-height theorem.

## Pack two independent choices into 12 bits

For a binary word w of length b with both extreme bits one, let P_w be its digit polynomial, with the low bit the constant term. The following four 12-bit words have identical P_w(X)P_w(X⁻¹):

    100101000111   101011000011   110000110101   111000101001

Equivalently each nonnegative distance d counts the same pairs of one-bits, including d=0. The displayed identity can be checked just by multiplication (the replay does it by shift and intersection). This is the classical [homometric-set invariant](https://epubs.siam.org/doi/10.1137/0603035), stronger than equality of a single integer reversal product. The first integer reversal-product quartet in [Hadamard's two-clone inverse](hadamard_ferrers_two_clone_inverse_reversal_product_20261211.md) is precisely this set.

Choose any of the four words independently in each factor of
    Z(X) = ∏_(i=0,…,k−1) P_(w_i)(X^(12^i)).
There are no carries: every term has a unique radix-12 exponent address. All words have length ℓ=12^k, and the complete set of their exponent digits at position i recovers w_i. Polynomial autocorrelation stays fixed because it multiplies. Evaluating X^(ℓ−1)Z(X)Z(X⁻¹) at X=2 proves that for z=Z(2), Q=rev_ℓ(z), there is one common product K=zQ. This replaces 4^k bits of span for 2^k choices in [Kaczynski's construction](kaczynski_ferrers_two_clone_unbounded_height_fibers_20261211.md) by 12^k bits for 4^k choices. One may freely mix four-bit binary packets and these 12-bit quaternary packets at different radix positions.

## Read the height difference exactly, not via a radical-inverse error bound

Put L=2^ℓ, r≥0, S=2^r, λ=LS−1. Use the two-clone inverse with outer reads (λQ,V)=(λQ,z) and middle read z. Then J=LλK, A=2J−λK and B=2J+K, independent of the word. The first-mark suffix read U=(2L−1)z−1 does not depend on r. The start is
    H_r(Q)=2A+D(λQ)+G(U)−1,
where D(0)=G(0)=1 and
    D(2q)=D(q),       D(2q+1)=D(q)−q−(q mod 2),
    G(2u)=G(u)+u+(u mod 2),   G(2u+1)=G(u).
These are the recurrences from the inverse and [Hadamard's adjacent centers](hadamard_ferrers_renewable_adjacent_two_clone_centers_20261211.md). Hadamard independently used this complement multiplier for asymptotic linear separation; the following block calculation makes the slope exact at every padding length.

By the D recurrence, 1−D is the sum of 2^(j−i−1) over all one-bit pairs i<j, plus their distance-one count. In order from low to high, λQ has three blocks: the ℓ-bit complement of C=Q−1, then r ones, then C. Denote the low block by W=L−1−C and let W*=rev_ℓ(W). Both interfaces have zero adjacent-pair charge, since the top bit of W and the lowest bit of C are zero. The weighted cross terms low/middle, middle/high, low/high are respectively
    (S−1)W*,  (S−1)C,  S·CW*.
Subtract the r=0 cross terms. The extra noninternal charge is
    (S−1)[(C+1)(W*+1)−1] = (S−1)[(3L/2)Q−K−1],
using W*+1=3L/2−rev_ℓ(Q). The internal middle charge is the same for all four base choices and all products. Thus, for any two outer addresses Q and Q′ in one family,
    H_r(Q)−H_r(Q′)
      = H_0(Q)−H_0(Q′) − (2^r−1)(3L/2)(Q−Q′).
In particular one marked cross-scale difference H_r−H_0, after subtracting the known changes in 2A and the all-ones block, recovers Q exactly. No binary search through candidates or asymptotic expansion is needed for that readout.

## Uniform size and spacing

The recurrences give 1−2q≤D(q)≤1 and 0≤G(u)≤2u+1 by induction. At r=0, q=(L−1)Q<L² and U<2L², so the total variation of H_0 across the packet is less than 6L²+2. Distinct Q are odd, hence their difference has magnitude at least two. Take r=ℓ+3+max(0,ceil(log₂ M)−2ℓ); the exact slope then dominates the initial variation by at least M and puts the starts in decreasing Q-order. Prefix λQ has exactly 2ℓ+r bits, both middle z and suffix z−1 have ℓ (z>L/2 is odd), and the two marked vertices and the apex add three. The rail starts L and ends R, so the transitive spine with the apex closes into a spanning directed cycle. Orders and responses agree across the family, not across all M.

Replay: 2,047 trimmed words through length 12 (maximum homometric multiplicity 1 through 3, then 2 through 11, then 4), and 336 exact packet/padding checks, including independent physical rail counts through the 144-bit packet.

<details><summary>Node.js exact replay</summary>

```js
const assert=require("node:assert/strict");
const seed=["100101000111","101011000011","110000110101","111000101001"];
const rev=(x,l)=>{let y=0n;for(let i=0;i<l;i++){y=2n*y+(x&1n);x>>=1n;}return y;};
function hist(x){let a=[];for(let d=0;x>>d;d++){let y=x&(x>>d),c=0;while(y){y&=y-1;c++;}a.push(c);}return a.join(",");}
let census=0;
for(let l=2;l<=12;l++){
 const groups=new Map();
 for(let q=(1<<(l-1))+1;q<1<<l;q+=2){const k=hist(q);groups.set(k,(groups.get(k)||0)+1);census++;}
 assert.equal(Math.max(...groups.values()),l<=3?1:l<12?2:4);
}
assert.equal(new Set(seed.map(x=>hist(parseInt(x,2)))).size,1);
function D(q){let d=1n;while(q){const b=q&1n;q>>=1n;if(b)d-=q+(q&1n);}return d;}
function G(u){let g=1n;while(u){const b=u&1n;u>>=1n;if(!b)g+=u+(u&1n);}return g;}
function physical(Q,V,z,l){
 const w=(x,a,b)=>x.toString(2).replace(/[01]/g,v=>v==="1"?a:b);
 const P=w(Q,"L","R"),X=w(z,"L","R").split("").reverse().join(""),S=w(V-1n,"R","L").split("").reverse().join("");
 assert.equal(X.length,l);
 const H=w=>{let h=BigInt(+(w[0]==="L")+(w.at(-1)==="R")),p=0n;
 for(let i=0;i<w.length;i++){if(w[i]==="R")h+=p;else if(w[i-1]==="R")h++;
 p=2n*p+BigInt(w[i]==="L");}return h;};
 const h=H(P+"R"+X+"R"+S),a=H(P+"RR"+X+"R"+S),b=H(P+"R"+X+"RR"+S),c=H(P+"RR"+X+"RR"+S);
 return [h,(a-h)/2n,(b-h)/2n,(c-a-b+h)/4n];
}
let checks=0;
for(let k=1;k<=3;k++){
 const l=12**k,L=1n<<BigInt(l),Z=[];
 for(let j=0;j<4**k;j++){
  let z=1n;
  for(let i=0;i<k;i++){
   let block=0n,chars=[...seed[(j>>(2*i))&3]].reverse();
   for(let e=0;e<12;e++)if(chars[e]==="1")block|=1n<<BigInt(e*12**i);
   z*=block;
  }
  Z.push(z);
 }
 assert.equal(new Set(Z).size,4**k);
 const K=Z[0]*rev(Z[0],l), base=Z[0];
 for(const r of [0,1,3,l+3]){
  const s=1n<<BigInt(r),lam=L*s-1n,J=L*lam*K,A=2n*J-lam*K,B=2n*J+K;
  const h0=z=>D((L-1n)*rev(z,l))+G((2n*L-1n)*z-1n);
  const starts=[];
  for(const z of Z){
   const Q=rev(z,l),V=z,U=(2n*L-1n)*z-1n;
   assert.equal(z*Q,K);
   const H=2n*A+D(lam*Q)+G(U)-1n;
   const Hbase=2n*A+D(lam*rev(base,l))+G((2n*L-1n)*base-1n)-1n;
   assert.equal(H-Hbase,h0(z)-h0(base)-(s-1n)*3n*(L/2n)*(Q-rev(base,l)));
   if(k<=2)assert.deepEqual(physical(lam*Q,V,z,l),[H,A,B,J]);
   starts.push([Q,H]);checks++;
  }
  if(r===l+3){starts.sort((a,b)=>a[0]<b[0]?-1:1);for(let j=1;j<starts.length;j++)assert(starts[j-1][1]-starts[j][1]>=L*L);}
 }
}
console.log({census,checks});
```
</details>
