# One Rule 90 phase distinguishes positions of actual Rule 30 run ends

On the public Rule 30 impulse, rows 14 and 17 both have eight right ends of one-runs, four on each side of the stationary center and three at even sites. Nevertheless, their Rule 90 contributions at the same late propagation age **2P−2**, for every dyadic P>17, have different center parity. The actual source supports and their live positions are:

| Actual source row | All right ends | Ends reaching the stationary center at age 2P−2 |
|---:|:---|:---|
| 14 | −13, −10, −5, −1, 3, 8, 11, 14 | −10, 14 |
| 17 | −16, −11, −8, −3, 3, 7, 10, 17 | 10 |

This answers an address-versus-count question about the actual nonlinear sources, not just arbitrarily chosen artificial tapes. The compared end rows have the same propagation age, so counting their contributions refers to different absolute arrival times. It is not a comparison of the complete Rule 30 center at those times.

## Exact shell stamp for a single marked source row

Over F₂ the Rule 30 bit is a XOR (b OR c), whereas Rule 90 gives a XOR c. Their difference is b(1−c), precisely the indicator of the **right end** of a one-run in the old row. If A denotes Rule 90 and e_s the right-end row of the actual time-s state u_s, then

    u_(s+1)=A u_s XOR e_s,
    u_T=A^T u_0 XOR Σ_(s<T) A^(T−1−s)e_s.

For a source at absolute radius r, propagation age a=2P−q and 1≤q≤P, with r<P, the stationary center receives its contribution exactly when

    r≥q, r≡q mod 2, and ((r−q)/2) AND (q−1) = 0.

Indeed the reflected binomial index is (a+r)/2. If r≥q it is P+(r−q)/2, and the lower binary digits of a are P−q, the bitwise complement of q−1. Lucas's theorem gives the mask condition. If r<q and the parities match, the index is P−(q−r)/2. Its low digits are the complement of (q−r)/2−1 and cannot be a submask of P−q: this would require q−1 to be a submask of the strictly smaller (q−r)/2−1. At q=2 the condition reduces to r≡2 mod4. Hence the displayed contrast holds at every indicated shell, not just in a finite simulation.

The signed count here is the XOR of **named** positions, not the number of paths in a whole strip. More generally the packet for q=1 through the maximum source radius is triangular with diagonal one in the folded variables e_s(r) XOR e_s(−r). It recovers every such folded bit, but cannot distinguish reflected pairs, and ages before 2P do not observe the center source bit in this shell. This is a direct run-end application of the [Rule 90 stationary shell packet](https://github.com/eliottcassidy2000/math/blob/dd43764cea010f2bae6ffecb90896f1e88e6bb66/research/cauchy-rule90-finite-disturbance-dyadic-packets.md) and [packet inversion](https://github.com/eliottcassidy2000/math/blob/b8e5aa72d7ad52bc14c5fe75ad4b463b3bfec0ca/research/hadamard-rule90-dyadic-packet-inverse-and-full-jordan-chains.md), and complements the [integer run-current ledger](https://github.com/eliottcassidy2000/math/blob/e5c7226306234773b0975ea9b2bf2dab961464bc/research/littlewood-rule30-public-impulse-moment-and-seam-ledger.md). The complete sum mixes ages across source rows. Later terms can cancel the demonstrated contribution, so the Rule 30 prize remains open.

## Replay

```js
const n=64, ends=new Map();let u=1n;
for(let s=0;s<=n;s++){
 const S=u&~(u>>1n),xs=[];
 for(let j=0;j<=2*s;j++)if((S>>BigInt(j))&1n)xs.push(j-s);
 ends.set(s,xs);u=(u<<2n)^((u<<1n)|u);
}
function gate(r,q){return r>=q&&((r-q)&1)===0&&(((r-q)/2)&(q-1))===0;}
const x=ends.get(14),y=ends.get(17);
if(x.join()!=="-13,-10,-5,-1,3,8,11,14"||y.join()!=="-16,-11,-8,-3,3,7,10,17")throw Error("source");
if(x.filter(z=>gate(Math.abs(z),2)).join()!=="-10,14"||
   y.filter(z=>gate(Math.abs(z),2)).join()!=="10") throw Error("phase");
let checks=0;
for(const P of [128,256,512])for(let q=1;q<=P;q++){
 const age=2*P-q;
 for(const S of ends.values())for(const x of S){
  const k=(age+x)/2;
  const direct=Number.isInteger(k)&&k>=0&&((age&k)===k);
  if(direct!==gate(Math.abs(x),q))throw Error([P,q,x]);
  checks++;
 }
}
console.log(checks);
```
