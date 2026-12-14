# Erdős #242: the next safe-prime deficit has one exceptional orbit

[Shannon’s fixed-port short-arc theorem](https://github.com/eliottcassidy2000/math/commit/ef87168c553aebcdf160929c33aa5d40f971563e) works uniformly through deficit \(\lfloor r/3\rfloor+2\) for safe primes \(q=2r+1\), r prime, r≥5. The exact next level is now as follows.

**Theorem.** At \(j=\lfloor r/3\rfloor+3\), with \(k=r-j\) active copies, an opposite-free divisor box either has only square factors, or lies in a generator coordinate of least-absolute-exponent mass at most r−1, **except** for one inverse-class generator orbit: q=23 and five active copies \((1,1,8,8,8)\) in a generator exponent coordinate. At q=23 this expands to five inverse-class multisets. In particular the short-arc theorem actually extends one further deficit for **every safe prime q≥47**, where the proof is uniform and analytic. This is a fixed-port classification, not a proof that a successful port always exists for Erdős #242.

Use logs in \(C_{2r}\). A mixed opposite-free subset-sum set and all its intermediate sumsets are aperiodic: order two in the stabilizer gives opposites; order r and a nonsquare in the final set would fill both cosets. A factor of order two is impossible as well. Therefore each grouped sumset of cardinality s contributes at least s−1 by the aperiodic Kneser bound, as in Shannon’s proof. It is harmless to orient individual inverse classes by changing signs: this only translates the full subset-sum set.

## 1. Three triples force a usable dominant direction

For r>3 safe, r≡2 mod 3. At this deficit r=3j−7 and k=2j−7. For q≥47 we have j≥10. Let M be the largest inverse-direction multiplicity. If \(M≤j−5\), partition the copies into three triples and j−8 pairs with distinct directions inside each group, by distributing direction-sorted copies cyclically into j−5 bins. A pair buys one extra point of growth; each triple buys at least three, since among its eight sums at most one collision is possible. Indeed a collision requires a complementary-pair equality, and two distinct such equalities would force an order-two direction. The total extra growth is j+1, contradicting the bound |D|≤r. Thus \(M≥j−4\).

## 2. Generator majority: the thin overflow arc cannot support all the copies

Orient the majority to the generator 1, giving I=[0,M]. Every subset of outliers must have sum in the principal allowed arc [−B,B], where B=r−M−1; otherwise its translate of I meets the opposite of I. Turn each individual outlier positive in [1,B]. If \(M≥j−3\), then \(3B<2r\) and a first positive partial sum crossing B cannot reach the upper allowed arc. Thus the total outlier mass is at most B.

The only extra case is M=j−4, so \(B=2j−4\) and \(2r=3B−2\). Call an outlier large if it is B, B−1, or B−2. If total mass exceeds B, at least one is large: an accumulation of terms ≤B−3 cannot cross B without hitting the forbidden arc. Moreover if the largest large term is B−a, all small terms together have sum ≤a, by the same first-crossing argument starting at B−a. For any two large terms their deficits from B sum to at most two, since their pair must reach the upper allowed arc starting at 2B−2.

- If a large term equals B, there are no small terms. Thus there are j−3≥7 large terms. If a deficit equals two, all the other deficits are zero, and four zeros produce residue B+2, forbidden. Otherwise all deficits are zero or one. Five ones give residue 2B−3, forbidden; if there are at most four ones, at least three zeros are present, and a chosen four with at most one deficit one gives B+1 or B+2, also forbidden.
- If none equals B, every large deficit must equal one (there are more than two large terms, since the small terms together have mass ≤2). Hence there is at most one small term, leaving at least six large terms. Five ones again give the contradiction.

This proves the generator mass bound even on the thin borderline.

## 3. Square majority: reduce to a short interval in the square-root coordinate

Write the group as \(C_2×C_r\), orient the majority to a=(0,1), and choose one nonsquare (1,t). Its union with the majority gives intervals I=[0,M] and t+I in the two layers. Opposite-freeness requires \(|t|_r>M\). The base |D| bound after adding the rest by Kneser is k+M+1, so M≤j−1 and spare growth beyond one per remaining copy is j−M−1≤3.

For any square outlier, its shift in the two intervals buys at least two in each layer. The shift formula is \(\min(|v|_r,M+1,r−M−1)\) per layer, with the last two terms greater than four here. Thus it must have absolute shift two, and can occur only at M=j−4. There is at most one such outlier: two copies oriented to +2 expand both layers by four, paying six extra growth instead of at most three. In particular there are several nonsquare copies, since k−M≥j−6≥4.

For any other nonsquare (1,s), its two interval shifts are u=s+t and v=s−t. Their least absolute magnitudes sum to at most four, because adding the one copy can increase size by at most four. Choose signed representatives u,v. If both are nonzero and have the same parity, t=(u−v)/2 is small (absolute value ≤2), impossible. If both are nonzero with different parity, their magnitudes are 1 and 2, so \(2t,2s\) have least absolute values 1 or 3. If one shift is zero, \(s=±t\), and the other shift cannot have magnitude two or four (which would make t small), so its magnitude is one or three again.

Let b=(1,1/2) in \(C_2×C_r\), so 2b=a and b generates. Orient the copies so the majority has exponent 2 in this coordinate, its possible square outlier has exponent 4, and all nonsquares have exponents 1 or 3. If a 1 occurs, it joins the M twos into a full integer interval, and all remaining steps ≤4 preserve interval filling. Opposite-freeness then implies mass ≤r−1. If no 1 occurs, all nonsquares are 3. The M twos and one three already fill every integer from 2 to (their total−2), including both endpoints of that inner interval. Adding any of the remaining steps (3 or 4) preserves this interior-interval property with the new total. The final mass is at least \(3k-M≥5j-20≥r+2\), hence exponent r is realized, a contradiction.

## 4. The two small safe primes and a compact replay

At q=11 there is just one active copy at this deficit; every nonsquare other than the forbidden order-two step is a generator. At q=23, the finite census yields 95 mixed opposite-free inverse-class multisets at k=5, of which exactly five fail the mass bound. They are one generator orbit represented by Cayley’s \((1,1,8,8,8)\), minimum mass 12. At k=4 (one further deficit, not part of the theorem), the same census gives 130 mixed failures and ten exceptional multisets in two generator orbits \((1,1,6,8)\) and \((1,4,4,5)\).

The following exact sign-folded enumeration checks the small case. Removing a sign translates the subset-sum set, and rejection is hereditary because a larger set retains any already-created opposite pair. Generator reduction is then a finite quotient, not an independent normalization of each exponent.

```js
function census(k){
 const n=22,r=11,B=(1<<22)-1, G=[1,3,5,7,9];
 const rot=(s,a)=>((s<<a)|(s>>>(n-a)))&B;
 const m=(g,a)=>{let y=g*a%n;return Math.min(y,n-y);};
 let mixed=0,bad=0,orb=new Set();
 function walk(f,s){
  if(f.length===k){
   if(!f.some(a=>a&1))return;
   mixed++;
   if(G.some(g=>f.reduce((t,a)=>t+m(g,a),0)<r))return;
   bad++;
   orb.add(G.map(g=>f.map(a=>m(g,a)).sort((a,b)=>a-b).join(",")).sort()[0]);
   return;
  }
  for(let a=f.at(-1)??1;a<r;a++){const t=s|rot(s,a);if(!(t&rot(t,r)))walk([...f,a],t);}
 }
 walk([],1);return [mixed,bad,[...orb].sort()];
}
if(JSON.stringify([census(5),census(4)])!=='[[95,5,["1,1,8,8,8"]],[130,10,["1,1,6,8","1,4,4,5"]]]')throw Error("census");
```
