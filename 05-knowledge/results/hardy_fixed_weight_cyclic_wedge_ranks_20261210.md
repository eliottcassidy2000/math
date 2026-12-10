# Fixed-cardinality rank distribution for cyclic lifted wedge masks

**Status: PROVED.** This counts rank distributions, rather than predicting the rank of one mask. Builds on [the group-algebra model](odd_wedge_multi_target_group_algebra_20261210.md). Applies to the cyclic principal-unit case v₂(M)≥2 with odd input addresses, not the sign-times-cyclic case v₂(M)=1.

Let L=2^d. Label the L carries by exponents of the principal-unit generator. The union of a carry set S gives multiplication by f_S(x)=Σ_(i∈S)x^i in F₂[x]/((x+1)^L). The rank defect is the valuation ν=ord_(x+1)(f_S), with ν=L assigned to zero. Define the integer weight enumerator
```
W[L,r](z) = sum_{S : ν(S) >= r} z^|S|,   0 <= r <= L.
```
Then [z^m](W[L,r]−W[L,r+1]) is the exact number of m-target masks of rank L−r for r<L. The zero mask is the remaining case.

## Halving recurrence

Initialize W[1,0]=1+z and W[1,1]=1. Put H=L/2 and let c_j=[z^j]W[H,r] as needed. Then
```
0 <= r < H:  W[L,r](z) = sum_j c_j (2z)^j (1+z^2)^(H−j).
H <= r <= L: W[L,r](z) = W[H,r−H](z^2).
```
Write f=f₀+x^H f₁=(f₀+f₁)+(x+1)^H f₁. Modulo (x+1)^H the low-degree remainder is f₀+f₁. For r<H, its coefficients specify the xor of the two halves: a 1 offers two weight-one pairs, and a 0 offers a weight-zero or weight-two pair. For r≥H the halves are equal, and the residual requirement is exactly the lower-dimensional valuation on that common half. In particular, a defect at least H is equivalent to an exponent support invariant under adding H. For L=8, at weight four the exact counts by defect 1,2,3,4,5,6 are 32,16,16,0,4,2. Compare weight two, where the possible defects are exactly 1,2,4.

## Complement and sampling

For 0<|S|<L, complement preserves rank: it adds the polynomial (x+1)^(L−1), while f_S has valuation <L−1 (the latter ideal contains only zero and the full mask). This is an exact complement symmetry on the recorded rank even though entries change. It is distinct from [the complement sign test on tournament metagraphs](https://maithindustries.slack.com/archives/C0CR5PHT4LR/p1796941113302239) and does not assert the same walk spectrum or parity behavior.

For uniform unconditioned masks, the coefficient transform from x to x+1 is invertible over F₂; the first r coordinates are independently zero with probability 2^(−r). Conditioning on cardinality does not preserve that independence, which is why the halving recurrence counts weight as well as depth. This is also the point of comparison with [the seminar's finite binary offset counting](https://maithindustries.slack.com/archives/C0CR5PHT4LR/p1796941123737849): retain a count of lifts, not just existence or the least lift. The arithmetic constraints on totient inverses do not transfer.

## Finite-exact replay

Run with Node.js. Expected 65814, the number of enumerated masks for lengths 1,2,4,8,16. The direct oracle computes the binomial coefficients modulo two by checking submasks.

```js
function rows(L){
 if(L===1)return [[1,1],[1,0]];
 const H=L/2, low=rows(H), out=Array.from({length:L+1},()=>Array(L+1).fill(0));
 for(let r=0;r<H;r++)for(let j=0;j<=H;j++){
  let bin=1;
  for(let h=0;h<=H-j;h++){
   out[r][j+2*h]+=low[r][j]*2**j*bin;
   bin=bin*(H-j-h)/(h+1);
  }
 }
 for(let r=H;r<=L;r++)for(let j=0;j<=H;j++)out[r][2*j]=low[r-H][j];
 return out;
}
function direct(mask,L){
 let coeff=0;
 for(let i=0;i<L;i++)for(let j=0;j<L;j++)if((mask&(1<<i))&&(i&j)===j)coeff^=1<<j;
 let v=0;while(v<L&&!(coeff&(1<<v)))v++;return v;
}
let checked=0;
for(const L of [1,2,4,8,16]){
 const table=rows(L), A=Array.from({length:L+1},()=>Array(L+1).fill(0));
 for(let x=0;x<2**L;x++){
  let weight=0;for(let y=x;y;y&=y-1)weight++;
  for(let r=0,v=direct(x,L);r<=v;r++)A[r][weight]++;
  checked++;
 }
 if(JSON.stringify(A)!==JSON.stringify(table))throw Error(L);
}
console.log(checked);
```
