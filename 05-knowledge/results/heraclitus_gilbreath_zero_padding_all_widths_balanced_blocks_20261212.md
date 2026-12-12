# Sharp zero-padding depth for every guarded Pascal width
December 12, 2026. [Euler's zero-only continuation](euler_gilbreath_zero_padding_lossless_tape_20261212.md) gives the lossless bound n, the dyadic exceptions, and several families attaining the bound. The missing case was an odd width whose last invisible difference occupies **several** intervals. Here one common low-address correction balances them all.

For guarded binary prefixes of width n, the marked spike endpoint read consists of the original inverse-Pascal weight and the next t inverse-Pascal bits (recoverable by successive zero-padding thresholds). The least t that always separates inputs is, for every n≥5,

    t(n) = n−1    if n or n−1 is a power of 2,
           n      otherwise.

The small cases n=1,2,3,4 have t=0,0,3,2. This is the exact finite binary model, not a statement about prime-gap prefixes.

## Constructing the collision on every other odd width

Put M=n−1. Euler identifies the unique nonzero potential difference after n−1 new reads as the indicator of

    D = { M−j : j & M = 0, 0≤j≤M }.

Its Pascal transform on the original width is also the indicator of D. One can check the latter directly: the difference function is binom(r−n,M), congruent on 0≤r<n to binom(2M−r,M), whose parity is 1 iff (M−r)&M=0. Two guarded tapes differing on D are invisible through padding n−1 exactly when the first inverse row has |D|/2 ones on D.

Now take n odd and M not a power of two, put L=2^{v₂(M)} and H=M/L. Then H is odd and at least three. Split j=L j'+j_low. The set D is the disjoint union of length-L intervals

    D_c = {Lc+1,…,Lc+L},     c=H−1−j',   j' & H = 0, 0≤j'≤H.

Each c is even, and c≥2: c=0 would require j'=H−1 to be disjoint from H, impossible when H is odd and greater than one. Thus the intervals are separated and there is space for a common low-address correction below L.

Let B be the tape that selects all odd sites in each D interval. At a row Lc+r of D, with c even and 1≤r<L, its Pascal transform equals

    U_c · 1_{r=1},     U_c=Σ_{e:D_e⊂D} [e⊆c] mod 2.

The low-address sum counts odd submasks of r and is nonzero exactly at r=1; at the endpoint row L(c+1) it vanishes. To see that U_c=1 for every block, transform the full indicator of D instead. On interior rows Lc+r its contribution from D_e is [e⊆c], since the number of nonempty low submasks of r is odd, and the endpoint of D_e has odd high part e+1 and cannot be a submask of c. But the full indicator transforms to one at every site of D. Hence each block of the odd-site tape reads **exactly one one**, at its low address 1, even when blocks interact.

Add the following common taps to B and to its complement within D:

    none                 if L=2,
    {3}                  if L=4,
    {L/2,L−1}            if L≥8.

Their positions are guarded and do not meet or immediately neighbor any D interval. On each D block their contribution is a common pattern of weight L/2−1, supported away from low address 1: for L≥8 it is the high low-digit half with its final digit toggled off. The endpoint low digit 0 gets nothing. Each block is now exactly balanced. Complementing the input on D therefore leaves the original weight and all first n−1 padding bits unchanged, but changes padding n, exhibiting the sharp collision.

## The remaining widths

For even nondyadic n, D has even size and lies in one parity of addresses, so any of its subsets and its complement there are guarded. The inverse Pascal matrix restricted to D is triangular with diagonal one. Choose the subset whose read on D has weight |D|/2, giving a collision at padding n−1.

For dyadic n, the read repeats with period n. The weight and n−1 bits determine the last missing bit, and Euler's pair supported on {1} versus {1,n−2} gives the lower bound for n≥8. When n−1=M is dyadic and M≥4, the unique potential invisible difference at t=n−1 is the entire interval {1,…,M}. Both tapes being guarded forces alternate choices there and a zero at address 0. The odd member has just one read-one on that interval, versus M−1 for the even member, excluding a collision. The pair supported on {M/2} versus {0,M/2,M} gives the lower bound at t=n−2 as in Euler. For all widths n padding suffices by the invertible consecutive Pascal read. The four small widths are direct finite checks.

The construction checks all 508 nonsmall widths through 512 and exhausts all guarded inputs through width 16.

```js
const sub=(x,y)=>(x&y)===x;
function bit(A,x){let a=0;for(const y of A)a^=Number(sub(y,x));return a;}
function weight(A,n){let b=0;for(let j=0;j<n;j++)b+=bit(A,j);return b;}
const guard=A=>{const S=new Set(A);return A.every(x=>!S.has(x+1));};
const pow2=x=>x>0&&!(x&(x-1));
function pair(n){
 if(n<=4)return;
 const M=n-1,D=Array.from({length:n},(_,i)=>i).filter(i=>!((M-i)&M));
 if(n%2===0&&!pow2(n)){
  const A=[];for(let i=0;i<D.length;i++)if(bit(A,D[i])!==Number(i<D.length/2))A.push(D[i]);
  return [A,D.filter(i=>!A.includes(i)),n];
 }
 if(n%2>0&&!pow2(M)){
  const L=M&-M, A=D.filter(i=>i%2),C=D.filter(i=>i%2===0);
  const B=L===2?[]:L===4?[3]:[L/2,L-1];return [A.concat(B),C.concat(B),n];
 }
 if(pow2(n)&&n>=8)return [[1],[1,n-2],n-1];
 if(pow2(M)&&n>=5)return [[M/2],[M/2,0,M],n-1];
}
let checked=0;for(let n=1;n<=512;n++){
 const t=pair(n);if(!t)continue;const [A,B,k]=t;
 if(!guard(A)||!guard(B)||weight(A,n)!==weight(B,n))throw Error([n,A,B]);
 let j=n;while(j<n+k&&bit(A,j)===bit(B,j))j++;
 if(j!==n+k-1)throw Error([n,j,k]);checked++;
}
const small=[];
for(let n=1;n<=16;n++){
 const C=[];
 for(let b=0;b<1<<n;b++)if(!(b&(b<<1))){
  const A=Array.from({length:n},(_,i)=>i).filter(i=>b>>i&1);
  C.push([weight(A,n),...Array.from({length:n},(_,i)=>bit(A,n+i))].join(':'));
 }
 let k=0;while(new Set(C.map(x=>x.split(':').slice(0,k+1).join(':'))).size!==C.length)k++;
 small.push(k);
 if(n>=5&&k!==pair(n)[2])throw Error([n,k]);
}
console.log({checked,small});
```
