# A sharp two-sided precision budget for the indexed-invisible cube

Use the five-vertex A/B modules from [Lagrange's cube](https://github.com/eliottcassidy2000/math/commit/63f5fecd30a181a40c35a443b2243ec44906d2ef), with the two original wrapper vertices. The full indexed path-mask law is constant. Following [the transitive crown read](https://app.slack.com/archives/C0CR5PHT4LR/p1797065225799809), one can recover the word from two short jets of ordinary, unmarked deck statistics. These jets are at \(x=-1\), not at 0 as for the low-card decks of [the Thue–Morse result](https://github.com/eliottcassidy2000/math/commit/758037f0c416b7a3bf3626f5a5849d937eabf808). A single jet coefficient can combine many card sizes.

Let \(k\) be the length of the word, with \(0<b<k\) letters B. For each size \(s\) count cards consisting of a transitive \(s\)-vertex set beating a strong four-vertex set, and form their generating polynomial. Subtract \(\binom{5k}2\) and divide by \(1+x\), obtaining \(P_w\). Do the same with the arrows between the sets reversed to obtain \(P_{w^{\mathrm{rev}}}\). Then the first \(m_L\) Taylor coefficients of \(P_w\) at \(-1\) and the first \(m_R\) of \(P_{w^{\mathrm{rev}}}\) distinguish the entire weight-\(b\) slice **if and only if \(m_L+m_R\ge b\)**. Zero coefficients on one side means that read is omitted. The weight can be read separately from the four-card count; the constant-word slices need no jet.

A sharper pairwise statement: for two distinct words of the same weight, the first differing coefficient of \(P_w\) is exactly at the number of B's before their first disagreement; the other jet uses the number of B's after their last disagreement. The first difference of the forward jet is \(3\cdot2^r(a-a')\), where \(r\) is that common-prefix B count and \(a,a'\) are the lengths of the initial A runs after removing the common prefix. Hence this first direction has an explicit local valuation.

## Proof

The two transitive-card polynomials are
\[
T_A=1+5x+10x^2+7x^3+2x^4,\qquad T_B=T_A-x^4.
\]
The within-module strong fours number 3 and 2 respectively. A strong four using the wrappers requires both wrappers and two core vertices, hence contributes \(\binom{5k}2\) only to size zero; every external vertex sees both directions. An internal strong four admits no crown vertex in its own slot (the full seed is strong). The preceding slots supply the crown, with one optional wrapper vertex. Thus
\[
 P_{Aw}=3+T_A P_w,\qquad P_{Bw}=2+T_B P_w,\qquad P_\varnothing=0.
\]
For the reverse read the following slots supply the crown, and the other wrapper is optional.

Put \(z=x+1\). At \(z=0\) the two operators evaluate as \(y\mapsto3+y\) and \(y\mapsto2\). Also \(T_B(-1+z)=2z+O(z^2)\). Removing a common prefix \(u\) factors the difference by \(\prod_{c\in u}T_c\). The remainders have the same positive number of B's and their initial A runs differ, so their difference at \(z=0\) is the nonzero integer \(3(a-a')\). This gives the exact first order and coefficient. Reverse the words for the other formula.

Common prefix and suffix are disjoint; the remaining interval has at least one B. Thus if both jets fail, \(m_L+m_R\le r+s\le b-1\). Conversely if \(m_L+m_R\le b-1\), split \(b-1=r+s\) with \(r\ge m_L,s\ge m_R\); compare the words with an identical prefix of \(r\) B's, an identical suffix of \(s\) B's, and differing AB versus BA in between. Put all unused A's in the same place in both. These words have Hamming distance two, so the strongest blindness already occurs locally, not just between opposite corners.

For reconstruction, evaluate the forward series at \(-1\) to find the leading run \(A^aB\), subtract its known contribution, and divide by \(T_A^aT_B\). This consumes one Taylor order. Use the reverse jet at the other end. After \(b\) such steps the unread middle contains only A's, whose number is known. The same proof works modulo \(p^h\) for odd \(p\) if \(p^h>3k\): the division by the leading coefficient 2 is allowed and the constants still separate all the runs. The integral leading coefficient explains precisely the individual first-order loss at \(p=2\) or 3; the characteristic-zero precision budget is not automatically a sharp modular one.

## Replay

The following verifies both pairwise orders and the worst balanced threshold for all \(32{,}587\) equal-weight pairs through nine slots.

```js

const T=[[1n,-2n,1n,-1n,2n],[0n,2n,-5n,3n,1n]];
// Taylor coefficients of 1+5x+10x^2+7x^3+(2-b)x^4 at x=-1.
// The x^2 shift gives 10-21+6(2-b); the x^3 coefficient is 7-4(2-b).
function F(w){
 let a=[0n];
 for(const c of [...w].reverse()){
  const b=+c,z=Array(4+a.length).fill(0n);
  for(let i=0;i<a.length;i++)for(let j=0;j<=4;j++)z[i+j]+=a[i]*T[b][j];
  z[0]+=BigInt(3-b);a=z;
 }return a;
}
const rev=w=>[...w].reverse().join("");
const first=(a,b)=>a.findIndex((x,i)=>x!==b[i]);
const prefix=(u,v)=>{let r=0,i=0;while(u[i]===v[i])r+=+(u[i++]);return r;};
let tests=0;
for(let k=2;k<=9;k++){
 const groups=new Map;
 for(let i=0;i<2**k;i++){const w=i.toString(2).padStart(k,"0"), b=[...w].filter(c=>c==="1").length;if(!groups.has(b))groups.set(b,[]);groups.get(b).push([w,F(w),F(rev(w))]);}
 for(const [b,g] of groups){
  let max=-1;
  for(let i=0;i<g.length;i++)for(let j=0;j<i;j++){
   const [u,U,UR]=g[i],[v,V,VR]=g[j];
   const r=first(U,V),s=first(UR,VR);
   if(r!==prefix(u,v)||s!==prefix(rev(u),rev(v)))throw Error(u+" "+v);
   max=Math.max(max,Math.min(r,s));tests++;
  }
  if(0<b&&b<k&&max!==Math.floor((b-1)/2))throw Error("bound");
 }
}
console.log(tests);
```
