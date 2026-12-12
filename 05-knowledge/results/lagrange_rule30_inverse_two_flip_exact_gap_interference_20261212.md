# A two-cell gap maximizes cancellation of two Rule 30 inverse errors

[Euclid's inverse-noise law](https://github.com/eliottcassidy2000/math/commit/30a87d42516aa01f7d31662e64231f0e80cc5591) gives mean damage five from one target flip. Inspired by the [finite-edit cancellation in the Collatz inverse](https://github.com/eliottcassidy2000/math/commit/353c1c82a53740866d8ef1531c1dac3566d2f06c), flip exactly two bits at distance L≥1 in a fair iid target tape. The two inverse tapes disagree in a finite set almost surely. Their exact expected Hamming distance is

    10 − S_(L−1),
    Σ_(n≥0) S_n z^n = (5+3z+(7/4)z²)/(1−z/2−z³/4).

Thus adjacent flips cost 5 in expectation, distance two costs 4.5, and distance three costs 5.5. Distance two is the unique minimum over all L. At distance one or two the two edits can leave exactly **one** source-bit difference, with probability 1/4 in either case; at larger gaps that cannot happen. This is spatial damage on Haar tapes, not the center of a single-seed evolution.

## First flip, gap, and second flip

Read right to left using the inverse pair maps 0↦(0,2,3,3), 1↦(2,0,1,1) on the two-bit states 00,01,10,11. For coupled tapes use Euclid's six classes P,Q,A,B,C,D, with P,Q diagonal; A={02,03}, B={12,13}, C={01}, D={23}. Only A and B produce an immediate source-bit discrepancy. After the first (rightmost) flipped output the class distribution is half A and half B. Let P₀ be the common-symbol transition and P₁ the opposite-symbol transition, averaging the original fair bit. The expected damage from the current pair onward under common symbols, including its current bit, is the potential

    V=(0,0,6,4,6,0).

For instance A earns one then goes equally to A or B; B earns one then goes equally to C or D; C goes to A; D coalesces. Switching the transition from P₀ to P₁ at the second flip changes the expected future damage by

    (P₁−P₀)V = (6,4,−2,2,−6,4).

At any common-gap step the two diagonal masses become equal in aggregate: every transition to a diagonal state gives half P and half Q. Hence after L−1 common steps the total expected damage is five plus the expectation of this increment. Subtracting from the independent sum of ten gives S_(L−1), the transient state average of the positive vector (7,3,11,1) on A,B,C,D. In particular every gap saves something.

The transient transition has rows A→(A,B)/2, B→(C,D)/2, C→A, D→exit. Its characteristic polynomial is λ(λ³−λ²/2−1/4); the zero-eigenvalue term cancels for this initial vector and reward, as direct substitution at n=3 checks. Thus S₀=5, S₁=11/2, S₂=9/2 and S_n=S_(n−1)/2+S_(n−3)/4 for n≥3. The initial maximum 11/2 cannot be matched later because the coefficients sum to 3/4.

For the one-difference event, the right flip necessarily contributes the first disagreement. With L=1 it must land in A and then in D under the left flip. With L=2 it must land in B then in C on the common step, and the left flip coalesces it. These give 1/4 each. Surviving at least two common steps with no new disagreement requires coalescing before the left flip; the latter then forces a second disagreement. This proves the sharp one-bit statement.

## The overlap coefficient in independent noise

The exact total pair saving is Σ S_n=39, which is the magnitude of the negative quadratic coefficient in Euclid's iid crossover law 5e−39e²+O(e³). This identification can also be made by differentiating finite windows: the linear contribution sums single flips, and the mixed quadratic contributions sum the two-flip change minus the single-flip changes. The interaction is absolutely summable because a common reset word between the flips kills it, and any subsequent common reset to their left kills its remaining effect. Both waits have exponential tails, uniformly in the entering states. Truncating the window at a sufficiently large multiple of log(1/e) makes the reset tail o(e²) and the probability bound for terms with three or more flipped bits O(e³ log³(1/e)). Translation then sums the expected interaction over gaps exactly once. Thus the 39 comes from literal two-flip overlap, not a fit to noisy tapes.

The replay independently enumerates 262,128 branches across gaps 1 through 14, using the literal inverse maps and exact continuation values.

```js
const g=[[0,2,3,3],[2,0,1,1]];
const c=(i,j)=>{
 if(i===j)return i<2?0:1;
 const a=Math.min(i,j),b=Math.max(i,j);
 return b===1?4:a===2?5:a===0?2:3;
};
const value=[0,0,6,4,6,0],reward=[0,0,1,1,0,0],twop=[2,2,0,1,0,2];
const S=[5,5.5,4.5];
for(let i=3;i<15;i++)S[i]=S[i-1]/2+S[i-3]/4;
let branches=0;
for(let L=1;L<=14;L++){
 let sum=0,one=0,n=0;
 for(let u=0;u<4;u++)for(let w=0;w<1<<(L+1);w++){
  let i=u,j=u,R=0,k=0;
  for(let p=L;p>=0;p--){
   const b=w>>p&1;
   i=g[b][i];j=g[b^+(p===L||p===0)][j];
   k=c(i,j);R+=reward[k];
  }
  sum+=R+value[k]-reward[k];
  if(R===1)one+=twop[k];
  n++;
 }
 if(sum!==n*(10-S[L-1])||one!==(L<=2?n/2:0))throw Error([L,n,sum,one]);
 branches+=n;
}
console.log({branches,expect:S.map(q=>10-q),savingSum:(5+3+7/4)/(1-.5-.25)});
```
