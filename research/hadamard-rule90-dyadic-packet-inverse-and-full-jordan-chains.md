# The full Jordan chains of the Rule 90 dyadic shell packet

The [dyadic boundary packet](https://github.com/eliottcassidy2000/math/blob/dd43764cea010f2bae6ffecb90896f1e88e6bb66/research/cauchy-rule90-finite-disturbance-dyadic-packets.md) maps a folded, public finite disturbance a_d to the final D ticks of each large shell. Here the transform gets an explicit inverse and a full integral-address (mod 2) decomposition. These are benign fixed-input cellular-automaton symmetries, not claims about Rule 30, prime gaps, or any random generator.

Let T be the map a↦b over F₂^D. Its transpose is composition on the truncated monomials y,…,y^D by
```
F(y)=y/(1+y²).
```
Indeed, the coefficient of a_(q+2s) in b_q is binom(q+s−1,s) mod 2, by the displayed disjoint-bit test in the source. That is the coefficient of y^(q+2s) in F(y)^q. Thus the inverse is the transpose of composition by the explicit series
```
G(y)=y+y³+y⁷+y^15+y^31+… = sum_(j≥1) y^(2^j−1).
```
It satisfies G=y+yG², hence F(G)=y, so (T^−1)_qd=[y^d]G(y)^q. The address exponents in the inverse are Mersenne numbers because of the Frobenius square in this elementary equation; no primality assumption is involved.

## One Jordan chain per exact dyadic valuation

For each e≥0 with 2^e≤D let n_e be the number of indices q≤D of valuation e. Then the full Jordan list of T has **exactly one unipotent block of size n_e for each e**. In particular
```
rank((T−I)^s) = sum_e max(0,n_e−s).
```
The exact order of T is the least power of two at least ceil(D/2); for D≥2 this is 2^(ceil(log₂D)−1). At D=64 the chain sizes are 32,16,8,4,2,1,1 and the order is 32.

To prove it, pass to the transpose and set E(H)=H(F(y))−H(y). Each valuation class of monomials spans an invariant space: if q=2^e m with m odd, F(y)^q has exponents exactly of valuation e wherever its coefficients are nonzero, by parity and Frobenius. Since F=y+y³+…, the lowest remaining term of E(y^q) has exponent q+2^(e+1) and coefficient one. The next allowed exponent is exactly the next position in the same valuation class. Thus starting at its smallest index, the successive E-iterates form a triangular basis of the entire class, a single Jordan chain. Transpose preserves the resulting ranks and blocks. In characteristic two (I+E)^(2^j)=I+E^(2^j), giving the sharp order. The proof uses all the marked valuation classes, rather than collapsing a whole shell to its weight.

In the archived [Rule 90 and Rule 150 integral word-count staircases](https://github.com/eliottcassidy2000/math/commit/76c817d17036beee5c064c1c1226713dc863d0e6) a single marked population direction absorbs a factor of two per scale. Here a distinct observable, the finite disturbance packet, shows a complementary structure: one entire nilpotent ladder per valuation. It is a fixed-site Rule 90 result; the moving Gilbreath wall still has different geometry and additional integer heights.

## Direct replay of the packet matrix

```js
function replay(D){
 const p=(q,d)=>{let s=(d-q)/2;return Number(s>=0&&Number.isInteger(s)&&!(s&(q-1)));};
 const E=Array.from({length:D},(_,q)=>Array.from({length:D},(_,d)=>d>q?p(q+1,d+1):0));
 let W=Array.from({length:D},(_,q)=>Array.from({length:D},(_,d)=>+(q===d)));
 function rank(A){let a=A.map(x=>x.slice()),k=0;
 for(let j=0;j<a[0].length;j++){let i=a.findIndex((v,i)=>i>=k&&v[j]);if(i<0)continue;[a[i],a[k]]=[a[k],a[i]];
 for(let i=k+1;i<a.length;i++)if(a[i][j])for(let d=j;d<a[i].length;d++)a[i][d]^=a[k][d];k++}
 return k;
 }
 for(let s=0;s<=Math.ceil(D/2);s++){
  let expected=0;
  for(let i=1;i<=D;i++)if(i+2*(i&-i)*s<=D)expected++;
  if(rank(W)!==expected)throw Error([D,s]);
  W=W.map(row=>row.map((_,j)=>row.reduce((t,a,i)=>t^(a&E[i][j]),0)));
 }
}
for(let D=1;D<=48;D++)replay(D);
```
