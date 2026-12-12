# Column-by-column parity separates two regular Frobenius minimax problems

On H × H for an odd additive group H of size m ≡ 3 (mod 4), write g_k(x,y)=(x+k,-y). In the **column-local class**, cross-column directions are a regular orientation depending just on horizontal difference. Each column can be any regular tournament on the vertical labels and need not use the paired chart. For this class the common worst nonzero-shift price is at least m(m−1)/2. In particular it is **351 or 353** if H=Z/27, and **exactly 351** if H is additive F_27.

This strengthens the column-local result in [the synchronized seven-necklace construction](./littlewood_shared_regular_frobenius_27_minimax_20261212.md). It does not replace the lower bound 339 for arbitrary regular tournaments; that case may move arcs across columns.

## A parity necklace coming from the whole orientation

Write h=(m−1)/2 and let T_x be the regular tournament within column x. Comparing there with the reflected column T_{x+k}, the vertical antipodal errors form a matching of size a_x(k). Each error endpoint must meet another discrepancy because both column tournaments have equal outdegrees. Thus the local disagreement count d_x(k) satisfies d_x(k)>=2a_x(k).

Fix any reference orientation on the labeled vertical points and assign T_x the sign e_x=(-1)^(number of edges differing from the reference). Transport through the reflection y -> -y multiplies this sign by (-1)^h=-1: each transposition contributes one reversal on its own pair, and all two-element pair orbits contribute even signed parity. Equivalently orientation parity of relabeling is independent of T_x, by composition of signed pair permutations. Therefore d_x(k) is odd exactly when e_x=e_{x+k}. We obtain the stronger, columnwise inequality
```
D_k >= 2 sum_x a_x(k) + #{ x : e_x = e_(x+k) }.
```
Each of the h reflection-pair banks is a binary necklace, and the signs e_x supply one more necklace. A binary function with b plus signs has total agreements b^2+(m−b)^2 over all shifts, including m at shift zero. Its mean over nonzero shifts is at least h. Averaging yields 2h^2+h=mh. Equality at the minimax forces all h+1 necklaces to be balanced and all local inequalities to be equalities for every distinct pair of columns.

For H=Z/27 the synchronized construction gives worst 353. Each global D_k is odd: every orbit of the odd-order horizontal translation on the set of 13 nonzero vertical pairs yields an even cycle of g_k, and their count has odd parity, or equivalently the number of same-sign positions of the orientation-parity necklace is odd. Thus the column-local optimum is either 351 or 353. If it is 351, the additional necessary equalities above require a genuinely different column chart from the synchronized paired one.

## Sharpness over the field

For H=(F_q,+), q ≡ 3 (mod 4), take the quadratic-character necklace with the value at zero replaced by +1. At a nonzero shift k, its correlation sum is −1: counting z^2=x(x+k) by factoring (2x+k−2z)(2x+k+2z)=k^2 gives q−1 solutions and hence the claimed quadratic-character sum. The two zero replacements cancel because the character is odd. So all nonzero shifts give h same-sign positions.

Use the same necklace for all groups of the synchronized construction, with (h−1)/2 four-vertex groups and one triangle. The argument that all vertical degrees balance works unchanged (each four-vertex group exchanges exactly two wins per vertex with any other group, and also exactly two wins per triangle vertex against each group). Every nonzero shift has cost [4*(h−1)/2+3]h=mh. In the order-27 field this is 351. This comparison uses the additive field label set as a horizontal clock, not a claim that the cyclic elliptic label group equals that field.

## Tiny independent checks

For q=3,7,11,19,23,31 the prime-field test returns m(m−1)/2 directly. At q=27 the same calculation works using the field rather than residues: with t^3=t+1 in F_3[t], form the thirteen nonzero squares and include 0 as the plus sign. The enumerated correlation over all 26 nonzero shifts gives thirteen agreements each.

```js
const d=x=>[x%3,Math.floor(x/3)%3,Math.floor(x/9)];
const code=(a,b,c)=>a%3+3*(b%3)+9*(c%3);
function add(x,y){const a=d(x),b=d(y);return code(a[0]+b[0],a[1]+b[1],a[2]+b[2]);}
function mul(x,y){
 const a=d(x),b=d(y),c=[0,0,0,0,0];
 for(let i=0;i<3;i++)for(let j=0;j<3;j++)c[i+j]+=a[i]*b[j];
 for(let j=4;j>=3;j--){c[j-3]+=c[j];c[j-2]+=c[j];}
 return code(...c);
}
const R=new Set(Array.from({length:27},(_,i)=>mul(i,i)));
if(R.size!==14)throw Error("not a balanced necklace");
for(let k=1;k<27;k++){
 let a=0;for(let x=0;x<27;x++)a+=R.has(x)===R.has(add(x,k));
 if(a!==13)throw Error("not flat");
}
```
