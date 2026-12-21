# One triangular seam makes the 78,557 cover register reversible

**Result:** a reciprocal order-three seam makes the existing two-channel Sierpiński cover observer invertible. It identifies the 78,557 CRT class from any one full snapshot without an extra rail read. This concerns a fixed seven-prime bank; it does not prove Sierpiński minimality.

Start with the [covered-address versus cellular-clock atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/sierpinski-78557-covered-address-versus-cellular-clock.md) and the [untwisted arithmetic-fiber calculation](ramanujan_78557_rule90_shadows_exact_arithmetic_fibers_20261213.md). The [trivalent state-sum manuscript](https://hexagonmath.org/pdf/2612.03566v1), especially its path-state and mirror discussion, suggests retaining an oriented transport instead of just adjacency. What follows is an independent characteristic-two calculation; it does not use that manuscript’s categorical conclusions or identify its complex weights with ours.

## Two binary channels, unchanged local triangle, one changed seam

Write a pair of bits as an element of F4, with 1, w, w² the three nonzero symbols and w²+w+1=0. Multiplication by w rotates this triangle. Put a vector at each site of a cyclic register of even length N≥4. Let S be the shift which, on wrapping forward, applies an invertible binary-linear matrix G to the incoming vector. Then S^N applies G at every site. The backward shift applies G⁻¹ at the same seam. A step is D=S+S⁻¹. Away from the seam it is exactly the old two-input XOR, so all local Pascal / Sierpiński triangle identities survive on cones not touching the seam.

The kernel is exactly two independent copies of Fix(G). Indeed Dx=0 iff S²x=x. For even N this forces S^N x=x, so every x_i is fixed by G. On these fixed vectors the shift is untwisted, and S²x=x then just means the even and odd rails are separately constant. Conversely all such assignments are annihilated. Thus a nontrivial reciprocal one-bit seam cannot repair the loss (GL(1,2) is trivial), whereas two bits suffice: use G(v)=wv, which fixes only zero. There is no sidecar. This is a minimal number of bits per site for this fixed **reciprocal linear-transport model**, not a lower bound for all possible observers.

For N=36 the whole map has exact order 2,044. As an F4-linear map the cyclic shift has polynomial x^36−w=(x^9−w)^4. In the reduction modulo x^9−w, x^27=1, so x^512=x⁻¹ and d=x+x⁻¹ satisfies d^512=d. Since d is a unit, d^511=1 in the reduction. Fourth power lifts that equality to x^36−w. The replay below gives an impulse of period 2,044, so the divisor upper bound is exact. The seam may be placed across any one edge by relabeling the ring.

## Arithmetic replay and the discarded cover

The ordered bank is (3,5,7,13,19,37,73). Assign symbol 1 to 3,5,13 and w to the other four, and XOR the hit symbols at each of the 36 exponent addresses. Direct replay verifies that the six study multipliers and the earlier counterfeit all read covered addresses exactly as their nonzero symbols. No claim is made that these two channels read OR correctly for arbitrary multipliers.

The archived counterfeit 5,090,410,167 differs from 78,557 by the prime-3 even-rail mask. Exactly one twisted time-one site, exponent address 35, detects the difference. In all higher rows a full snapshot separates them by invertibility. In fact it excludes **every** other residue class of the seven-prime bank: the channel-one seed has just one compatible residue mod 195 (167), and channel two just one mod 359,233 (78,557). The Chinese remainder theorem identifies k≡78,557 mod 70,050,435. This compares with the archived 12 and 30 odd CRT classes under ordinary time-one and time-two observation. The twist adds no prime tests. Neither the class recovery nor the six candidate checks excludes a cover using primes outside the bank.

## Self-contained exact check

```js
const N=36, I=Array.from({length:N},(_,i)=>i);
const ok=(p,s)=>{if(!p)throw Error(s)};
const same=(a,b)=>a.join("")===b.join("");
const W=[0,2,3,1], Winv=[0,3,1,2];
const twist=x=>I.map(i=>(i?x[i-1]:W[x[35]])^(i<35?x[i+1]:Winv[x[0]]));
const plain=x=>I.map(i=>x[(i+35)%36]^x[(i+1)%36]);
const P=[3,5,7,13,19,37,73], C=[1,1,2,1,2,2,2];
function hits(p,k) {
 let x=k%p,m=0n;
 for(let i=0;i<N;i++,x=x*2%p)if(x===p-1)m|=1n<<BigInt(i);
 return m;
}
function seed(k) {
 const h=P.map(p=>hits(p,k));
 return I.map(i=>{
   const on=h.map(m=>!!(m&(1n<<BigInt(i))));
   const v=on.reduce((s,y,j)=>s^(y?C[j]:0),0);
   ok(!!v===on.some(Boolean),"zero cancellation on tested multiplier");
   return v;
 });
}
const A=seed(78557), B=seed(5090410167);
ok(A.every(Boolean) && !B[0],"cover versus counterfeit");
ok(same(plain(A),plain(B)),"old collision");
const a=twist(A), b=twist(B);
ok(I.filter(i=>a[i]!==b[i]).join()==="35","seam site");
for (const k of [21181,22699,24737,55459,67607]) ok(!seed(k).every(Boolean),"candidate");
const e=I.map(i=>+(i===0)); let y=e, t=0;
do { y=twist(y); ++t; ok(t<=2044,"order upper bound"); } while(!same(y,e));
ok(t===2044,"exact impulse period");
for(const [bank,want] of [[[3,5,13],167],[[7,19,37,73],78557]]) {
 const M=bank.reduce((a,b)=>a*b,1);
 const h=bank.map(p=>Array.from({length:p},(_,k)=>hits(p,k)));
 const mask=k=>h.reduce((s,row,j)=>s^row[k%bank[j]],0n), good=[];
 for(let k=0;k<M;k++)if(mask(k)===mask(78557))good.push(k);
 ok(good.join()===String(want),"unique CRT residue");
}
```
