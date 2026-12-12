# Two wild breaks can make a raw square precision test impossible

This extends [Fermat's cyclic degree-p inertia-square criterion](https://github.com/eliottcassidy2000/math/commit/b4ada3d3b218ef6bf1e923908cd4c9d08ef22a9d) to a concrete cyclic degree-four counterexample to representative-independent raw-depth testing. In this quartic, one out of every four report depths has no raw threshold that works on arbitrary representatives. The report still determines liftability: one hidden digit must first be normalized. This is a local semilinear comparison, not global Frobenius descent.

Let K=F_q((t)) with q a power of 2, and adjoin
```
a²+a=t⁻¹,     b²+b=a³+a².
```
Each step is a totally ramified quadratic: its right-hand side has negative odd valuation in the preceding field, which a negative-valuation Artin–Schreier coboundary cannot have. The automorphism σ(a)=a+1, σ(b)=b+a has order four and preserves the equations. Normalize the L-valuation so v(t)=4, v(a)=−2, v(b)=−3, and choose π=a/b of valuation one.

Consider marked maps x↦σ^{a_i}(x)+c_i (the exponent a_i here is an integer, not the field element a) with a fixed odd-action anchor a_0. Report each translation modulo π^h, preserving the actions. Put U_i=1+σ+...+σ^{a_i−1}, with U_i=0 for exponent zero, and normalize y_i=c_i−U_i U_0⁻¹ c_0. As in Fermat, U_0 is an isometry and inverse isometry because it is multiplication by an odd integer on the residue-graded pieces. The anchor defect is (σ−1)U_0y_i, so its valuation is v((σ−1)y_i); exact liftability means each y_i has a base-ring representative modulo π^h.

## The collision and its exact filtered read

Set Δ=σπ−π. Direct substitution gives
```
Δ = (π/a+π²)/(1+π),    v(Δ)=2,
σ²π−π = a/[b(b+1)],    v(σ²π−π)=4.
```
Thus the lower breaks are 1 and 3. The equality a=π²/t+π follows by dividing the equation for b by a² and substituting b=a/π; applying σ−1 yields Δ²=t(1+Δ). The individual defects of π² and π³ both have valuation four. They cancel at the first digit:
```
(σ−1)(π³+π²)=Δ[π²+(π+1)Δ+Δ²]=Δ(π/a+Δ²),
```
with valuation five because v(π/a)=3. Consequently for y=b₀+b₁π+b₂π²+b₃π³, b_j∈O_K, the exact formula is
```
v((σ−1)y) = min(4v_K(b₁)+2, 4v_K(b₂+b₃)+4, 4v_K(b₃)+5).
```
The three valuations are in distinct residue classes modulo four, so no further leading cancellation is possible. The basis at the input is the original power basis: its valuations modulo four show that it is integral and that the three nonbase coefficients must vanish modulo t^{B_j} for liftability, where B_j=max(0,ceil((h−j)/4)), j=1,2,3.

## Sharp thresholds, and where raw testing fails

For any H, the defect formula imposes three independently filtered conditions: b₁∈t^{r₁}, b₂+b₃∈t^{r₂}, b₃∈t^{r₃}, with r_j=max(0,ceil((H−d_j)/4)) and d=(2,4,5). Hence depth H forces base-ring liftability iff r₁≥B₁ and r₃≥B₂ (as r₂≥r₃ and B₂≥B₃). This gives the sharp threshold to test whether **some** representative of the report has defect zero to the required depth:
```
h mod 4 :    0     1     2     3
H sharp :   h+2   h+1   h+1   h+3
```
At h=1 every report lifts and no defect needs checking. The sufficiency for liftable reports is by selecting a base representative; the minimality for bad reports follows by choosing a nonbase b₁, or choosing b₂=b₃ at the first still-allowed t-adic level.

For h≡0,1,2 modulo four, changing a representative by π^h changes the defect only at depth ≥H sharp by the same exact formula. The test is therefore raw and representative-independent for those classes. At h=4m+3 it cannot be raw for *any* depth: the liftable zero report has a representative t^mπ³ with defect valuation 4m+4, while the bad report represented by t^m(π²+π³) has defect valuation 4m+5. No single cutoff accepts the first arbitrary representative while rejecting the second. Here the reported b₃ has one fewer digit than b₂; set its unreported next digit to cancel the corresponding b₂ digit in b₂+b₃, and then test at H=h+3. This optimal completion is determined by the existing report, so there is no need to measure a new digit. If that visible b₂ digit is bad, it reappears in the remaining b₃ defect at depth h+2. This is the difference between exact liftability and the precision of one unnormalized square.

For independent uniform nonanchor reports, same-depth commuting uses r_j at H=h. At that depth the conditions above are defined on the reported digits and impose r₁+r₂+r₃ independent residue constraints. Therefore the fraction that actually lifts, conditional on same-depth commutation, is q^(−(number of nonanchor maps)·(B₁+B₂+B₃−r₁−r₂−r₃)). Per nonanchor map the exponent is 2 at h divisible by four, 1 otherwise for h≥2, and 0 at h=1.

Replay: directly expands the automorphism in F₂[[π]] modulo π³² and compares 4,094 normalized residue reports through h=11, including both hidden completions at h=3. From a=π²/t+π, the series t satisfies (π²+π)t²+(π²+1)t+π⁴=0. Wrap the JavaScript body in a function.

```js
const N=32n, mask=(1n<<N)-1n;
function mul(a,b){let z=0n;for(;b;b>>=1n,a=(a<<1n)&mask)if(b&1n)z^=a;return z;}
function inv1(z){let answer=1n,step=z;while(step){answer^=step;step=mul(step,z);}return answer;}
function val(z){if(!z)return Infinity;let n=0;while(!(z&1n)){n++;z>>=1n;}return n;}
let t=0n;for(let i=0;i<10;i++)t=mul(16n^mul(6n,mul(t,t)),inv1(4n));
const tp=t>>1n,delta=mul(mul(tp,inv1(tp))^4n,inv1(2n)),sigma=2n^delta;
if(val(delta)!==2)throw Error('delta');
function coeff(n){let r=0n,p=1n;for(;n;n>>=1,p=mul(p,t))if(n&1)r^=p;return r;}
const pw=x=>[1n,x,mul(x,x),mul(mul(x,x),x)];
const p=pw(2n),s=pw(sigma),out=[];let tests=0;
for(let h=1;h<=11;h++){
 let B=[0,1,2,3].map(j=>Math.max(0,Math.ceil((h-j)/4)));
 let count=0,good=0,maxBad=-Infinity;
 for(let y=0;y<1<<h;y++){
  const b=[0,0,0,0];
  for(let i=0;i<h;i++)b[i%4]|=(y>>i&1)<<Math.floor(i/4);
  let error=0n;for(let j=1;j<=3;j++)error^=mul(coeff(b[j]),p[j]^s[j]);
  const f=val(error),vp=n=>n?31-Math.clz32(n&-n):Infinity,expected=Math.min(4*vp(b[1])+2,4*vp(b[2]^b[3])+4,4*vp(b[3])+5);
  if(f!==expected)throw Error(h+':'+y);
  if(f>=h)count++;if(!b.slice(1).some(Boolean))good++;tests++;
 }
 out.push([h,count,good]);
}
return {tests,out,h3:[val(p[3]^s[3]),val(p[2]^s[2]),val(p[2]^s[2]^p[3]^s[3])]};
```
