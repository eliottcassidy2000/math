# The exact corruption budget for shifted ternary Pollock branch reads

[Hadamard's shifted summand theorem](https://app.slack.com/client/T0CR1TPT4VC/C0CR5PHT4LR/thread/C0CR5PHT4LR-1797061034.852119) determines the ambiguity of one shift and shows two shifts suffice beyond the threshold \(k>2s\). When a few marked reads can be lost or wrong, the correct parameter is the number of minimal disjoint ambiguity balls. It has a sharp parity dependence, and yields an exact error-correcting budget.

Let \(F(X)=(X^3-X)/6\) or \((2X^3+X)/3\). The unshifted target modulo \(3^k\) is trusted. One may take \(m\) ordinary reads \(F(X+h_i)\bmod3^k\) at fixed integer shifts divisible by \(3^s\); the output identifies one of the three inverse branches for that target. Count Hamming distance on the \(m\) shifted read symbols. Let \(J=1\) if \(k\le2s\); otherwise write \(L=\lfloor k/2\rfloor\) and put
\[
 J=\begin{cases}
 (3\cdot9^{L-s}+1)/4,& k=2L,\\
 (9^{L-s+1}-1)/4,& k=2L+1 .
 \end{cases}
\]
Then the best possible minimum distance, taken over all targets and all distinct pairs of branches, is
\[
 d_{\min}^{\rm opt}=m-\lceil m/J\rceil.
\]
For \(J>1\) the least number of readings that always corrects \(t\) wrong symbols and \(e\) erased symbols is exactly
\[
 \left\lceil\frac{J(2t+e+1)}{J-1}\right\rceil .
\]
For example when \(k=2s+1\) one wrong symbol requires six shifts; at \(k=2s+2\) it takes only four. The shifts can be distinct integers if desired; representatives differing by sufficiently large multiples of \(3^k\) have the same comparison profile. No claim about adaptive corrupted queries is needed.

**Ambiguity balls.** For a pair of branches let \(z\) be the third branch. Hadamard's difference formula, with \(k>v_3(h)=r\), says that this pair is tied at the shift \(h\) precisely on \(z\in h+3^{k-r}\mathbf Z_3\). For \(r\ge k\) it is tied everywhere. Conversely every \(z\in\mathbf Z_3\) occurs as a complementary branch for some trusted target, since one may take the target to be \(F(z)\). Thus the number of tied coordinates in the worst pair is exactly the maximum multiplicity of coverage by the chosen ambiguity balls.

If \(k\le2s\), all active balls contain zero. If \(k>2s\), then for \(s\le r<k/2\), the balls centered at elements of valuation \(r\) partition the valuation-\(r\) shell into \(2\cdot3^{k-2r-1}\) distinct balls. These shell partitions are pairwise disjoint. The higher-valuation shifts give centered balls \(3^{k-r}\mathbf Z_3\) nested around zero, with the smallest of them at \(r=\lceil k/2\rceil\). For \(k=2L\) this smallest centered ball is \(3^L\mathbf Z_3\), disjoint from all shell balls, so it contributes one more. For \(k=2L+1\) the smallest centered ball is still \(3^L\mathbf Z_3\), but it **contains** the two shell balls of valuation \(L\). It is therefore not minimal and can be replaced by either of them in an optimal bank. Summing the remaining disjoint minimal balls gives the stated \(J\).

**Sharp coding distance.** Each chosen shift ties every pair whose complementary root lies in at least one of the \(J\) minimal balls: the inclusion in that ball is obtained directly from the preceding classification. Assign each shift to one such contained ball. By pigeonhole some ball is assigned at least \(\lceil m/J\rceil\) shifts, giving the lower bound on the maximum tie count. Conversely distribute the shifts as evenly as possible among the \(J\) minimal balls themselves. Disjointness makes their maximum coverage exactly \(\lceil m/J\rceil\). The elementary Hamming criterion \(d_{\min}>2t+e\) is necessary and sufficient for unique adversarial decoding after \(e\) erasures and \(t\) errors, giving the formula. The parity plateau from the odd centered ball is essential: simply counting it as a distinct independent remedy overestimates the robustness by one.

This is a local code for the inverse branches of a single summand, not a coverage theorem for sums of figurate numbers or the mixed Pollock chart.

## Replay

The script checks the catalogue of minimal ambiguity balls in 27 precision/valuation regimes and compares the ball rule with 66,060 literal translated polynomial comparisons.

```js
const pow=n=>3**n,mod=(x,m)=>(x%m+m)%m;
const vp=(s,k)=>{let r=0;while(r<k&&s%3===0){s/=3;r++;}return r;};
const J=(k,s)=>k<=2*s?1:k%2? (9**(Math.floor(k/2)-s+1)-1)/4:(3*9**(k/2-s)+1)/4;
let classes=0,pairs=0;
for(let k=1;k<=6;k++)for(let s=0;s<=k;s++){
 const banks=new Map();
 for(let h=0;h<pow(k);h+=pow(s)){
  const d=k-vp(h,k),a=h%pow(d);
  banks.set([d,a].join(),[d,a]);
 }
 const ar=[...banks.values()];
 const minimal=ar.filter(([d,a])=>!ar.some(([f,c])=>f>d&&c%pow(d)===a));
 if(minimal.length!==J(k,s))throw Error([k,s,minimal.length,J(k,s)]);classes++;
 if(k>4)continue;
 for(const F of [x=>(x*x*x-x)/6,x=>(2*x*x*x+x)/3]){
  const targets=Array.from({length:pow(k)},()=>[]);
  for(let x=0;x<pow(k+1);x++)targets[mod(F(x),pow(k))].push(x);
  for(let h=0;h<pow(k);h+=pow(s))for(const a of targets){
   if(a.length!==3)throw Error("branches");
   for(let j=0;j<3;j++){
    const x=a[(j+1)%3],y=a[(j+2)%3],z=a[j],D=k-vp(h,k);
    if((mod(F(x+h)-F(y+h),pow(k))===0)!==(mod(z-h,pow(D))===0))throw Error([k,h,a,j]);pairs++;
   }
  }
 }
}
console.log({classes,pairs});
```
