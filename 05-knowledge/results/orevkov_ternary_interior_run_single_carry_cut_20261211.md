# Interior 2-runs in the Orevkov Newton clock have one explicit carry cut

This extends the [three-state Newton support oracle](https://github.com/eliottcassidy2000/math/commit/aad35a70f642a912ebab1183cf99bb8fc4e73676) and [Euclid's exact terminal insertion law](https://app.slack.com/archives/C0CR5PHT4LR/p1796976449262919). The new case is an **interior** run of ternary 2 digits whose incoming carry is zero and whose outgoing carry must be one. Unlike a terminal run it cannot use a carry-free solution. Nevertheless its transfer has an explicit cut on either side of slope 3/2, with no digit-by-digit search. This concerns the leading coefficient polynomial in the [Orevkov boundary problem](https://hexagonmath.org/2612.00809v2), not the full planar Jacobian conjecture.

Write the run's positions as i_0 through i_0+m-1. Use the existing normalization L=3v-2u, R=v>0 for the supporting slope u/v. Costs per digit are L 3^i a + R(a+b), subject to

    2a + b + c = 2 + 3c'.

**Cut formula.** In any optimum there is exactly one 0->1 transition, at the first available index i for which

    |L| 3^i >= R,

or at the last index if none qualifies. If equality holds and the next index is available, both those consecutive transitions are optimal, and these are the only tie cases. The cut is therefore symmetric about slope 3/2 even though the paths on its two sides are not. At slope 3/2 it occurs at the last index.

## Remove full excursions first

Carry 2 is unreachable from 0 and 1 in a 2-run. Any excursion 0->1->...->1->0 can be replaced locally by a 0->0 path, with a strict improvement.

For L>0 use a=0,b=2 throughout the replacing interval. If there are t steps, the original digit charge is at least 3+2(t-2)+1=2t, so it cannot gain in the R term; it pays strictly more in the positive L term since the entry digit a=2. For L<=0 use a=1,b=0 throughout. This has digit charge t<2t. It also maximizes the numerical index A on any zero-to-zero 2-run, since 2A+B=3^t-1 implies A<=(3^t-1)/2. The sign of L then favors the replacement too. Both replacements preserve the outside carries exactly, so a minimizer with endpoints 0,1 must have only one crossing.

## Compare neighboring cuts

Put x=L 3^i. The three retained one-step costs at that index are

    g_00(x) = min(2R,x+R),
    g_01(x) = 2x+3R,
    g_11(x) = min(x+3R,2x+2R).

If the cut is moved from i to i+1, the cost increases by
g_00(x)+g_01(3x)-g_01(x)-g_11(3x). With t=x/R this divided by R equals

    -t-1   if t<=1/3,
    2t-2   if 1/3<=t<=1,
    t-1    if t>=1.

Its sign is negative for |t|<1, positive for |t|>1, and zero precisely at t=±1. Since |t| triples at each index when nonzero, the claim follows. The stated costs plus the geometric formulas on each side give the run's total support cost directly. A run ending at carry zero is a different boundary problem; taking that boundary when the next digit actually needs a carry would miss the transition priced here.

For example, with support slope 3/2±1/(2·3^j), a sufficiently long interior 2-run has transitions at j and j+1 tied. At slope 3/2 itself the carry moves all the way to the last digit. The exact replay compares both the minimal costs and the complete cut tie sets with independent dynamic programming.

## Exact replay

```js

function dp(m,L,R,i0){
 let states=[{c:0n,K:0n},null,null], P=3n**BigInt(i0);
 for(let j=0;j<m;j++,P*=3n){
  const next=[null,null,null];
  for(let c=0;c<3;c++)if(states[c])for(let a=0;a<3;a++)for(let b=0;b<3;b++){
    const z=2*a+b+c-2;if(z<0||z%3)continue;
    const d=z/3, v=states[c].c+L*P*BigInt(a)+R*BigInt(a+b);
    const K=d===1&&c===0 ? (1n<<BigInt(j)) : states[c].K;
    if(next[d]==null||v<next[d].c)next[d]={c:v,K};
    else if(v===next[d].c)next[d].K|=K;
  }states=next;
 }return states[1];
}
function pred(m,L,R,i0){
 const abs=L<0n?-L:L;
 let k=0;
 while(k+1<m&&abs*3n**BigInt(i0+k)<R)k++;
 let mask=1n<<BigInt(k);
 if(k+1<m&&abs*3n**BigInt(i0+k)===R)mask|=1n<<BigInt(k+1);
 const min=(a,b)=>a<b?a:b;
 let v=0n;
 for(let j=0;j<m;j++){
  const x=L*3n**BigInt(i0+j);
  v+=j<k?min(2n*R,x+R):j===k?2n*x+3n*R:min(x+3n*R,2n*x+2n*R);
 }
 return {c:v,K:mask};
}
let cases=0;
for(let m=1;m<=20;m++)for(let s=0;s<4;s++)for(let l=-15;l<=15;l++)
 for(const r of [1,2,3,4,5,9,10,18,27,34,81,243,729]){
   const a=dp(m,BigInt(l),BigInt(r),s),b=pred(m,BigInt(l),BigInt(r),s);
   if(a.c!==b.c||a.K!==b.K)throw Error([m,s,l,r,String(a.c),String(a.K),String(b.c),String(b.K)].join('/'));
   cases++;
 }
console.log(cases);
```
