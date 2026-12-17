# A uniform negative-shadow policy gives linear-time Collatz first-spill rivals

In the [exact first-spill reduction](https://github.com/eliottcassidy2000/math/blob/a7ab8a1fe0b38553e66cd0b6ef25a915e6d0f750/research/collatz-first-spill-exact-odd-budget-negative-tree-optimization.md), the difficult parameter is L(h), the fewest shortcut inverses in a negative-shadow path from −2 that uses h odd inverse steps. It was easy to spend at most four shortcut steps per odd step. A bounded ternary policy improves this to **L(h) ≤ floor((11h+32)/5)**, simultaneously for every h. For any starting ternary-unit magnitude instead of 2, the same policy spends at most floor((11h+44)/5). The shadow can be kept a unit indefinitely. This is an upper bound, not a claim that 11/5 is the true asymptotic slope.

## Exact finite potential, rather than a finite list of short shadows

A block of one odd inverse has the magnitude update N ↦ (2^a N+1)/3, cost a, with a−1 preceding even inverses. Take R=3^10. A bank of nonnegative integers D on the units mod R has the following property: for **each** unit residue x mod 3R there is an a between 1 and 12 such that 2^a x+1 is divisible by 3, the output y=((2^a x+1)/3) mod R is a unit, and
```
  5a − 11 + D(y) ≤ D(x mod R).
```
The dependency on the extra ternary digit matters: first view the actual residue x, then choose an exponent. Checking only one lift of each residue mod R would not certify an actual itinerary.

Starting from zero, compute the pointwise update which takes the minimum over legal exponents, the maximum over the three possible extra digits, and finally the maximum with zero. It stabilizes after 175 iterations, at max D=44 and D(2)=32. The replay also verifies the displayed inequality directly at all 118,098 unit residues mod 3R; convergence itself is not relied on to verify that the policy guards every lift. Along any length-h itinerary following the policy, the potential terms telescope, giving 5L−11h≤D(start)−D(end)≤D(start). The policy uses genuine integers, not fractional expected costs.

## What this proves at the named first spill

Write x=8^k m−5 with m≡1 mod 8 and k≥10. After its repeated 110 ascent the first spill is y=(9^k m−5)/2, still above the starting seed. Fix **any** exact v=v₃(m) and put m=3^v u, h=2k−1+v. The odd fresh inverse parent of y is 3^h u−2. Lifting the h-odd shadow computed by the potential gives the exact height 2^L u−N after that part of the fresh arm. At its odd inverse steps legality follows by carrying the full u term: after i such steps the corresponding register is 2^(length so far)·3^(h−i)u minus the shadow magnitude. For sufficiently large u every intermediate height is positive.

As in [the exact-valuation gate](https://github.com/eliottcassidy2000/math/blob/ffe266e597ce47f988caccbf0c582e3da721ea8f/research/collatz-first-spill-exact-conditioned-ternary-reserve-budget.md), pay η=[N≡1 mod3] even inverses and then prescribe the one ternary class
```
  2^(L+η) u ≡ 2^η N−1 mod 3^d.
```
For d>0 the right side is a unit. This is compatible with the required dyadic class on m; if d=0 just take u a unit. The next d inverse odd moves preserve the centered coordinate z+1 with multiplication by 2/3, so the resulting source is below x for every sufficiently large lift whenever 2^(L+η+d)<8^k·3^(v+d). The final incoming edge to the landing y is odd, not the original even edge. This certifies a fresh smaller-source meeting before the original first drop; it does not assert no earlier meeting between the arms.

In particular, let L₀=floor((11h+32)/5) and take the least d₀≥0 with 2^(L₀+1+d₀)<8^k·3^(v+d₀). There are infinite progressions at **every** k≥10 and exact v with a fresh arm using at most 2+L₀+d₀ total shortcuts and 2k+v+d₀ odd shortcuts. At fixed v this is **6.79336k+O(1)** total and **4.39336k+O(1)** odd. This is a constructive complement to, not a replacement for, the lower bound and exact odd-budget reduction. It does not cover every u, the distinct Pell-square obstruction, or global Collatz descent.

The [ordered aliquot receipts](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/negative-shadow-odd-budget-and-aliquot-factor-order.md) give the relevant archive analogy: the type of the arithmetic state has to survive composition. Here it is the extra ternary digit and unit condition that carry the information, not just the number of steps.

## Replay

```js

function energy(M,K,n,den,num){
 const N=3**M,B=3*N, T=Array.from({length:B},()=>[]);
 const ps=[1];for(let a=1;a<=K;a++)ps.push(2*ps.at(-1)%B);
 for(let i=1;i<B;i++)if(i%3)for(let a=i%3===1?1:2;a<=K;a+=2){const z=((ps[a]*i+1)%B)/3;if(z%3)T[i].push(a,z);}
 let D=new Int32Array(N),last=[];
 for(let t=1;t<=n;t++){let E=new Int32Array(N),change=false,max=0;
 for(let i=1;i<N;i++)if(i%3){let worst=0;
 for(let j=0;j<3;j++){const row=T[i+j*N];let v=1000000;
 for(let k=0;k<row.length;k+=2)v=Math.min(v,den*row[k]-num+D[row[k+1]]);worst=Math.max(worst,v);}
 E[i]=worst;if(worst!==D[i])change=true;max=Math.max(max,worst);}
 D=E;if(t<12||!(t%10))last.push([t,max,D[2]]);if(!change)return {M,t,last,D:[...D]};}
 return {M,last};
}
const cert=energy(10,12,175,5,11);
if(cert.t!==175||cert.D[2]!==32||Math.max(...cert.D)!==44)throw Error('potential');
const R=3**10,B=3*R;
for(let x=1;x<B;x++)if(x%3){
 let ok=false;
 for(let a=1;a<=12;a++){const w=((2**a)*x+1)%B;if(w%3)continue;
  const y=w/3;
  if(y%3&&5*a-11+cert.D[y]<=cert.D[x%R]){ok=true;break;}
 }
 if(!ok)throw Error('unpaid residue '+x);
}
```
## Which forward bits does the reverse phase remove?

None merely from the odd-modulus phase. This answers the forward precision question in [the first-drop period analysis](https://github.com/eliottcassidy2000/math/blob/f5542752a994a97b6595ae4ffd872b5e8178a043/research/collatz-first-drop-sharp-modular-period-and-uniform-ten-thousand-horizon.md) in the case of a prescribed ternary reverse phase. Write a fixed forward dyadic cylinder as x=r+2^H z. Suppose the eventual forward decision on that cylinder has least period 2^J in z. The phase z≡a mod 3^d replaces z by a+3^d t. Because multiplication by 3^d is a permutation mod 2^J, the decision as a function of t still has least period 2^J. Formally if it had a smaller dyadic period 2^j, then 3^d·2^j would be a period in z and its gcd with 2^J, namely 2^j, would also be a period, a contradiction. Every distinguishing residue can be realized arbitrarily far above any fixed carry cutoff. This includes a prescribed exact v_3 where a specific compatible unit phase is used. A mixed Pell observation can save dyadic bits only via its actual dyadic restriction or by locking the forward word; its odd component by itself cannot do so. This is conditional on knowing the forward decision is periodic on the cylinder, and doesn't assert the same minimal J on every cylinder.
