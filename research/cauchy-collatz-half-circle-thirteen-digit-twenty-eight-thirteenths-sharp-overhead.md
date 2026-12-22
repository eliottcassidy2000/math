# Thirteen-digit half-circle transport: 28/13 with sharp additive prices

Dec 22, 2026. Extends [the twelve-digit 13/6 theorem](https://github.com/eliottcassidy2000/math/blob/b645567c056a1c72af43a63d5b6e1f9d63b8150e/research/cauchy-collatz-common-prefix-twelve-digit-circular-minimax-thirteen-sixths.md), Riemann's exact half-circle gauge and Shannon's independent sharp terminal fold, and [Euler's exact finite prefix DP](https://github.com/eliottcassidy2000/math/commit/b275b5003c2d50873a15c191f99d664b926b1713).

**New uniform bounds.** For any positive common endpoint family coprime to 3 with the necessary congruence modulo 3^h (or 3^(h+1) for terminal-unit), the ordinary and unit-preserving shared reverse costs satisfy
```
D_h <= floor((28h+45)/13)
T_h <= floor((28h+53)/13).
```
Both additive numerators are sharp at this particular slope: the actual ordinary h=10 witness 28267 mod 59049 needs 25, giving 13·25−28·10=45; the actual terminal-unit h=6 witness 2023 mod 2187 needs 17, giving 13·17−28·6=53. This improves the leading 13/6≈2.166667 to 28/13≈2.153846. It does not establish the optimal leading slope or first-hit descent in the forward orbit.

## Exact half-quotient Bellman operator

Work on the positive plus inverse y=(2^a x−1)/3. Let p=3^k, q=p/3. The representatives x≡1 mod3 are Y_j=4^j mod p for j=0,...,q−1. Each is paired with 2x mod p on the other shore. Legal exponents at representative x are even >=2, and the corresponding exponent at 2x is one smaller, with the same resulting address modulo q and same three possible lifts. Put u(x)=[x≡1 mod3]. For raw scored costs W=13 cost−28 horizon and h>=1, subtract 13u to give a corrected table V invariant on each pair. A state y on the second shore is read at rep(y)=2^(-1)y mod p. This pairing identity remains true for every horizon by induction after the first step, and for a fresh extra digit adversary: legal actions give identical sets of lifted next addresses under the pairing.

At j put z=(Y_j−1)/3. If z is a unit modulo q, write
```
A_j=26j + 13u(z) + max_(i=0,1,2) V(rep(z+iq)),
```
and otherwise A_j=infinity. Extend by A_(j+q)=A_j+26q. At Y_i the exact corrected Bellman step is min_{i<j<=i+q} A_j−26i−28−13. The strict future window is essential: no zero exponent. A single backward circular minimum computes the exact operator across every one of the q states. This is Riemann's half-shore reduction combined with the full odd-table circular scan, with no arbitrary delay cutoff.

At k=13, q=531441. Iterating max(0,T(V)) from zero stabilizes at iteration 340 with maximum 105 (corrected units); this alone gives the all-depth coefficient 28/13. The following stronger exact-horizon certificate uses no clipping. The corrected starting costs for h=1 at a representative are 13a−28−13, with a=2 normally and a=4 if the terminal-unit condition prohibits a=2. For the ordinary horizon start use a=2 always. In the unfolding, the maximum raw charge is max V+13 (the 1-shore carries the higher offset).

The entire half-table vectors satisfy
```
terminal unit: V_46 <= V_33; max raw score through 46 =53 (h=6).
ordinary:      V_51 <= V_25; max raw score through 51 =45 (h=10).
```
The inequality is componentwise in each case. The operator is monotone, so iterating the inequalities folds all later horizons by 13 and 26 respectively into the already checked range. This proves the sharp additive bounds. The choice on one actual endpoint supplies a common legal word for all other endpoints with the initial ternary congruence, because each inverse uses one digit of difference and multiplies it by 2^a. The minus rail follows by negating addresses. No adversary is allowed to alter a fixed endpoint; the minimax computation is a valid upper certificate on its actual path.

## Replay (entire vectors, not only maxima)
```js
const k=13,n=28,d=13,p=3**k,q=p/3,Y=new Int32Array(q),idx=new Int32Array(p);
let y=1;for(let j=0;j<q;j++){Y[j]=y;idx[y]=j;y=4*y%p}
let C=[],L=[],R=[],S=[],U=[];
for(let j=0;j<q;j++){
 let z=(Y[j]-1)/3;if(z%3===0)continue;
 let a=[z,z+q,z+2*q].map(w=>idx[w%3===1?w:(w+(w&1)*p)/2]);
 C.push(j);L.push(a[0]);R.push(a[1]);S.push(a[2]);U.push(z%3===1?d:0);
}
let cs=new Int32Array(C),ls=new Int32Array(L),rs=new Int32Array(R),
 ss=new Int32Array(S),us=new Int32Array(U),A=new Int32Array(q);A.fill(1e9);
function T(V,W,clip=false){
 let best=1e9;for(let i=0;i<cs.length;i++){
  let j=cs[i],v=Math.max(V[ls[i]],V[rs[i]],V[ss[i]])+2*d*j+us[i];
  A[j]=v;if(v<best)best=v
 }
 best+=2*d*q;let max=-1e9,changed=0;
 for(let j=q-1;j>=0;j--){let v=best-2*d*j-n-d;if(clip)v=Math.max(0,v);
  W[j]=v;max=Math.max(max,v);if(v!==V[j])changed++;if(A[j]<best)best=A[j]}
 return {max,changed};
}
function verify(unit,h1,h2,claimed){
 let V=new Int16Array(q),W=new Int16Array(q),max=-1e9;
 for(let j=0;j<q;j++){let a=2;if(unit&&((2**a*(Y[j]%9)-1)/3)%3===0)a+=2;
  V[j]=d*a-n-d;max=Math.max(max,V[j]+d)}
 let base,ma=max;
 for(let h=1;h<=h2;h++){
  ma=Math.max(ma,max);if(h===h1)base=V.slice();
  if(h===h2){for(let j=0;j<q;j++)if(V[j]>base[j])throw Error("vector");
   if(ma!==claimed)throw Error("max");break}
  max=T(V,W).max+d;[V,W]=[W,V]
 }
 console.log({unit,h1,h2,ma});
}
verify(true,33,46,53);verify(false,25,51,45);
```
The direct half-potential calculation also independently reproduces the 12-digit corrected 13/6 fixed point at iteration 493, range 0..60. At k=13 the candidate 15/7 did not stabilize by iteration 700; that is not a lower-bound certificate. The present 28/13 theorem is only the faster proved upper rate.

## Archive translations
- [September two-place Collatz crossing clock](https://github.com/eliottcassidy2000/math/commit/c647f499b57cd2f7aab98916c2c28bee7faec24e): keep the marked affine correction separate from the winding phase. The actual 28/13 transport certificate preserves both through the shared word.
- [October three-phase frontier scan and authenticated reflection contexts](https://github.com/eliottcassidy2000/math/commit/3bcd5899c913400249fd06cfb547415c07891b38): reflection phases with the same entry routes require actual named register verification. The two-shore quotient here is exact and the entire residual time vector closes.
- [October valuation-dependent debt cones and optimal terminal splits](https://github.com/eliottcassidy2000/math/commit/ea44263007b02dc5052521b4346844794bf6e033): a residual terminal allocation may pay the slack once instead of at each block. The new sharp 45 and 53 charges are directly comparable resource prices, not a proof about tournament spectra.

The physical common displacement receives the bound 2^(45/13)(2^(28/13)/3)^h in the ordinary case. A legal reverse transport still need not shrink or produce a forward first-hit certificate.
