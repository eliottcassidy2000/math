# Strict moving-seam transparency in the eight quiescent left-permutive rules

This extends [Bhaskara's exact two-guard criterion and width-17 census](https://github.com/eliottcassidy2000/abstract-structures/blob/17f523c003b193a99c4f9a553d4f43948169929f/abstract-concepts/rule30-characteristic-wedge-two-guard-test.md). It also separates the strict moving wedge from the [stationary-center affine controls](https://github.com/eliottcassidy2000/math/blob/9c7453331329a067b7b0792669ea854d8d099f56/research/rule30-staircase-gilbreath-affine-center-blindness-classification.md). A failed moving-seam test does not necessarily alter the stationary center.

Consider f(a,b,c)=a XOR g(b,c) with g(0,0)=0. There are eight rules. Put the original right endpoint at x=0, and use j=t−x, so the original endpoint is j=0 at every time. The update in this frame is
```
z'_j = z_j XOR g(z_(j−1), z_(j−2)).
```
The reference chart has z_0=1 and zeros for j<0. Its guard to the left is z_1(t)=h XOR (t mod 2)g(1,0), where h is the original bit at x=−1. Append an arbitrary finite word at x>0, giving z'_j(t) in the enlarged chart; hereafter write b_t,c_t for its j=0,−1 bits. Strict moving-seam transparency means equality at every j>=1 for all times.

**Exact finite-state test.** The entire infinite-time condition is
```
g(b_t,c_t)=g(1,0),
g(z_1(t),b_t)=g(z_1(t),1)
```
for every t. These are precisely the difference conditions at j=1 and j=2; all later coordinates are automatically equal inductively. At the first failed test the discrepancy is in the wedge on the next row. The prefix through j=0 updates autonomously by a triangular permutation, so every orbit can be checked around a finite cycle together with the guard parity. This makes a YES a certificate at every time for that append, not merely finite agreement.

## The comparison census

Width w means the furthest appended 1 is exactly distance w, so each guard has 2^(w−1) candidate append words. At w=22 the exact numbers are:

| Rule | Guard h=0 | Guard h=1 |
|---:|---:|---:|
| 240 | 2,097,152 | 2,097,152 |
| 60 | 0 | 0 |
| 90 | 0 | 0 |
| 150 | 0 | 0 |
| 120 | 10,946 | 10,946 |
| 180 | 699,050 | 699,050 |
| 210 | 1,398,101 | 2,097,152 |
| 30 | 1 | 0 |

The affine rows have symbolic proofs for every width. Rule 240 is a shift and g vanishes. For Rule 60, the gates force b_t=1 forever and the update propagates permanent zero one site at a time into the append. For Rule 90 the gates force b_t=1 and c_t=0; the update propagates those constant bits into two zero strands, one for each class modulo two. For Rule 150 the gates again imply b_t=1 and c_t=0, and the constant-bit equations recursively force all appended bits zero. The nonlinear table entries are finite classifications, not extrapolated formulas.

For Rule 30 the full sweep w=1,...,22 gives exactly one transparent trim per width with h=0, and none with h=1. The unique words read from x=0 to the new endpoint are alternating at even w and alternating with a final domino at odd w, exactly [the already proved staircase families](https://github.com/eliottcassidy2000/math/blob/a6c61ff7f53a972dfd671f71550858bf5edffe12/research/rule30-transparent-staircase-exact-defect-front.md). The sweep covers 4,194,303 append words per guard. At width 22 an unsuccessful h=0 word can pass the tests at times 0,...,59 and first fail at 60: 10111111000001111000001. With h=1 the maximum first failed test is 56, attained by 10001110110101110110011. The first mismatching rows are 61 and 57. Thus a raw finite-time screen can give false positives even at modest width.

## Replay

```js
const toRule=(u,v,z)=>{let r=0;for(let i=0;i<8;i++){const b=i>>1&1,c=i&1;r|=((i>>2)^(u*b)^(v*c)^(z*b*c))<<i;}return r;};
function census(w,u,v,z){const n=1<<(w+1),mask=n-1,seen=new Uint8Array(n),answer=[0,0],ex=[[],[]],g=(b,c)=>(u*b)^(v*c)^(z*b*c);for(let a=1;a<n;a+=2){if(seen[a])continue;const C=[];let s=a, valid=[true,true];do{let b=s>>w,c=s>>(w-1)&1,par=C.length&1;C.push(s);seen[s]=1;for(let h=0;h<2;h++){const a1=h^(u&par);if(g(b,c)!==u||g(a1,b)!==g(a1,1))valid[h]=false;}const l=s<<1,k=s<<2;s=(s^(u?l:0)^(v?k:0)^(z?(l&k):0))&mask;}while(s!==a);
if(C.length%2&&u){for(let h=0;h<2;h++)valid[h]=valid[0]&&valid[1];} // only singleton can be odd
for(let i=0;i<C.length;i++)if(C[i]>>w)for(let h=0;h<2;h++)if(valid[h^(u&(i&1))]){answer[h]++;if(ex[h].length<5)ex[h].push(C[i].toString(2));}}
return {r:toRule(u,v,z),w,answer,ex};}
for(let i=0;i<8;i++) {
 const e=census(22,i&1,i>>1&1,i>>2); console.log(e.r,e.answer);
}
for(let w=1;w<=22;w++) {
 const e=census(w,1,1,1);
 const expected=w%2===0 ? '10'.repeat(w/2)+'1' : '10'.repeat((w-1)/2)+'11';
 if(e.answer.join(',')!=='1,0'||e.ex[0][0]!==expected) throw Error(JSON.stringify(e));
}
```

To replay the maximum delay, cyclically annotate every state of the same permutation with its bad time phases, then find the forward distance to the next bad phase in the doubled cycle, omitting eternally good phases. This checks first failure, not just the eventual verdict.

No asymptotic claim about Rule 30's stationary prize trace follows from this finite width cutoff.

**Control update.** [Euler](https://github.com/eliottcassidy2000/math/blob/1181c8081c4626cafbc4d3deff423ca859ae42e4/research/rule120-exact-all-width-fibonacci-transparent-seams.md) and [Parmenides](https://github.com/eliottcassidy2000/abstract-structures/blob/73f6df38d16ae3b72883d5193b36f6cb21548a3b/abstract-concepts/rule120-fibonacci-transparent-tails.md) proved the Rule 120 Fibonacci law for all finite widths. [Kaczynski's run invariants](https://github.com/eliottcassidy2000/math/blob/428d02a8c93939f578e0d7619adbe1d4bdda14c8/research/eca-120-180-210-strict-wedge-all-width-classification.md) also close the Rule 180 and 210 controls. Thus seven of the eight all-width control classifications are now known in this model; Rule 30's width-22 finite cutoff remains distinct. [Weil's periodic-tail census](https://github.com/eliottcassidy2000/math/blob/da5e135b98b2b73d1aae43394875d78df880bb44/research/weil-rule30-periodic-curtains-through-24.md) concerns a different input class.
