# Rule 126 column counts are Stern-Brocot numerators and denominators

Use the [single-seed domino factorization](https://github.com/eliottcassidy2000/math/blob/4f89d723af2c0f4973e2b7d87807706725ab80c0/research/rule126-domino-pascal-exact-single-seed-and-fixed-columns.md) of Rule 126 and the [archived Stern–Brocot and Calkin–Wilf dictionary](https://github.com/eliottcassidy2000/math/blob/b8e2a70db05f1b1e31f4acc2d5be3ab85f8cd9b4/01-canon/theorems/THM-4057-stern-brocot-depth-pullback-and-rational-edge-tournament-gauge.md). The Stern pair gives the exact number of live times in a marked column, and its two coordinates distinguish which reset offsets are used, not merely how many.

Let L be a power of two, and take the block L≤t≤2L−1. Fix position x with u=|x|<L and let d=2L−1−t. Then

    column x is live iff 0≤d≤u and d & floor((u−d)/2) = 0.

At d=0 the row is full. For 1≤d≤u, symmetry reduces the calculation to x=u. Only the right lobe reaches this site, and its domino with left endpoint L−1 has evolved for s=L−1−d steps. Relative to its leftmost possible site, x is at offset u−d. The domino representation reads binomial coefficient binom(s,j) mod two with j=floor((u−d)/2); if u−d is negative the column is outside the lobe. Since s is the bit complement of d in a word of log₂ L bits, the Lucas parity condition is exactly d&j=0. This even identifies the earliest occupied time in the block, at d=u.

## Exact marked counts

Write u=d+2j+ε with ε∈{0,1}. The parity disjointness d&j=0 permits at bit i exactly one of three choices: contribute nothing, contribute 2^i to d, or contribute 2^(i+1) to 2j. Thus the generating series for counts indexed by u is

    (1+z) ∏_(i≥0) (1+z^(2^i)+z^(2^(i+1))).

The unprefactored product has coefficient h(u), the number of hyperbinary representations of u, with digits 0,1,2. Its recurrences h(2m+1)=h(m), h(2m)=h(m)+h(m−1) give h(u)=S(u+1) for Stern's diatomic S, with h(−1)=0 and S(0)=0,S(1)=1. The counts for ε=0 and ε=1 are separately S(u+1) and S(u). So **every sufficiently large dyadic block has exactly S(u)+S(u+1) live times in the column**, split by parity of u−d. The limit density is zero, but the total count through time T is (S(u)+S(u+1)) log₂ T+O_u(1), and the clocks in different columns are indexed by the same coprime integer pairs as the Calkin–Wilf reading of the archive.

Across 0≤u<2^m the maximum block count is F_(m+2), where F_1=F_2=1, and the sum is 3^m. The children of (S(u),S(u+1)) are (a,a+b) and (a+b,b). Their sums total 3(a+b). Sorting each pair, its components at generation m are at most F_m and F_(m+1); choosing the child retaining the larger component realizes both upper bounds together (with F_0=0). This gives an exact appearance of the Fibonacci number, not just a comparison of shared growth rates. The Pascal tiling enters through parity of the binomial at a named address; it does not make the integer Gilbreath wall or Rule 30's fixed-seed trace a Stern sequence.

## Direct replay

```js
const bit=1n<<1200n, cap=(bit<<1201n)-1n;
const F=x=>(((x<<1n)|x|(x>>1n))^((x<<1n)&x&(x>>1n)))&cap;
const stern=n=>n<2?n:(n%2?stern(n>>1)+stern((n>>1)+1):stern(n>>1));
let z=bit, checks=0, hit=[];
for(let t=0;t<1024;t++,z=F(z)){
 let L=1;while(2*L<=t)L*=2;
 if(t===0)continue;
 if(t===L)hit=Array(L).fill(0);
 const d=2*L-1-t;
 for(let x=0;x<L;x++){
  const q=d<=x&&(d&((x-d)>>1))===0;
  if(Boolean(z&(bit<<BigInt(x)))!==q||Boolean(z&(bit>>BigInt(x)))!==q)
   throw Error([L,x,d]);
  hit[x]+=Number(q);checks+=2;
 }
 if(!d)for(let x=0;x<L;x++)if(hit[x]!==stern(x)+stern(x+1))throw Error([L,x,hit[x]]);
}
console.log(checks); // 699050
```
