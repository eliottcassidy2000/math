# A radial coloring optimized before the unit translation is named

Let q=2^m for odd prime m≥5. Take the degree-(q−1) Frobenius-invariant radial retractions from F_q² to the four pinned binary points. For each one of the three nonzero binary directions e, measure the minimum label edits needed to commute with translation by e, allowing a different corrected map for each e. What is the smallest possible *worst* edit count over the three directions when the radial coloring must be chosen first?

Write N=(q−2)/m. If N≡2 mod 8, put c=(N−6)/4, A=mc, B=2m+1. The answer is
```
q²/2 − [1−A + 2A²+3AB+B²].
```
The unique optimal color inventory has k_0=c, all three k_e=c+2. If N≡6 mod 8, put c=(N−2)/4 with the same definitions of A and B. Then the answer is
```
q²/2 − [2−A+2A²+(B+2)A].
```
The optimum inventories are the balanced ones: one label gets c+2 orbits, the other three get c, and any label may be the high one. Thus the worst repair cost is 400 over F32, and 6160 over F128. This is not the cost of one repair that must satisfy both generators simultaneously.

## Proof

Use the [radial translation pair count and parity condition](https://github.com/eliottcassidy2000/absolute-shtuka/blob/c94f3266bad3624b66e28d9b848357966aa683f0/research/heraclitus-project11-radial-pinned-translation-repair.md). The N nonbinary projective Frobenius orbits split into four positive odd counts k_0,k_1,k_2,k_3. Put u_0=mk_0 and u_e=1+mk_e for nonzero labels. For a specified e, the number of successful unordered translated pairs is
```
1−u_0 + u_0 u_e + u_b u_(b+e).
```
The repair cost for that e is q²/2 minus this number, even when the repair must retain Frobenius and the four pins, by the orbitwise repair in the cited proof. A choice of e ranges over all three pairings of the four labels. If the u-values sorted increasingly are a,b,c',d, the **smallest** pair sum is ad+bc': swapping the partners of either ordered pair gives the two nonnegative exchange differences. Thus the objective to maximize is 1−u_0+ad+bc'. Their sum U=q+1 is fixed.

To prove that an unbalanced inventory cannot win, let D=d−a. Since |(a+d)−(b+c')|≤D, the exact identity
```
ad+bc' = U²/8 + ((a+d)−(b+c'))²/8 − ((d−a)²+(c'−b)²)/4
```
gives ad+bc'≤U²/8−D²/8. Also u_0≥U/4−3D/4. Therefore the loss from the benchmark 1+U²/8−U/4 is at least D(D−6)/8. The k-labels are odd integers, so an unbalanced inventory has a spread of at least 4 in k and D≥4m−1 after the three marked +1 offsets. Its loss is at least (4m−1)(4m−7)/8.

For a balanced inventory, N is 2 or 6 mod 8: since m is odd, mN≡6 mod 8 gives exactly those two cases. If N≡2, the unordered k-list is (c,c+2,c+2,c+2). When k_0=c, the sorted u-list is (A,A+B,A+B,A+B), giving the first formula and benchmark loss B(B−6)/8. Putting k_0 at the high level leaves the pair sum unchanged and loses 2m more on the −u_0 term. If N≡6, the list is (c,c,c,c+2). Substitution gives the second formula whether k_0 is high or low, with loss B(B+2)/8−1. Both balanced losses are strictly below (4m−1)(4m−7)/8 for every m≥5. Each balanced inventory is realized by assigning free projective orbits to labels, so the optimum is attained.

The asymptotic robust fraction is 3/8: the worst separately repaired direction costs (3/8)q²+O(m²). A map designed for *one named direction* can favor that direction with a very different inventory and cost about q²/4; neither comparison controls the simultaneous two-generator repair cost.

## Integer replay for the first four prime degrees
```js
function opt(m){
 const q=2**m,N=(q-2)/m,T=(N-4)/2;
 let best=-Infinity,picks=[];
 for(let a=0;a<=T;a++)for(let b=0;b<=T-a;b++)for(let c=b;2*c<=T-a-b;c++){
  const k=[a,b,c,T-a-b-c].map(x=>1+2*x);
  const u=k.map((v,i)=>m*v+(i>0?1:0)).sort((a,b)=>a-b);
  const z=1-m*k[0]+u[0]*u[3]+u[1]*u[2];
  if(z>best){best=z;picks=[];}
  if(z===best)picks.push(k);
 }
 const B=2*m+1, A=m*((N-(N%8===2?6:2))/4);
 const p=N%8===2?1-A+2*A*A+3*A*B+B*B:2-A+2*A*A+(B+2)*A;
 if(p!==best)throw Error("formula");
 return [m,q*q/2-best,picks];
}
for(const m of [5,7,11,13])console.log(opt(m));
```
