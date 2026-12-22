# The third hull coefficient detects exceptional quadruples

Extend [Cauchy's second-order correction](https://github.com/eliottcassidy2000/math/blob/d584fcc267c8919a4d7cabbc99ad944e7f0680aa/research/cauchy-gilbreath-noncrossing-fixed-defects-second-order-triple-correction.md). On a cyclic uniform partition into pairs and finitely many fixed exceptional larger labelled blocks, let B be the total exceptional size, J the number of triples, Q the number of quadruples. The connected-hull fraction is
```
e^(-1) [1+(B-5/2)/K
 +(B(B+1)/2-63/8-6J)/K^2
 + C3/K^3 + O_B(K^-4)],
C3 = -963/16 + 51B/8 + (7/2)binom(B,2)+binom(B,3)
     -(6B+21)J-24Q.
```
For pure pairs C3=-963/16; one triple -1097/16; one quadruple -539/16. Thus the first three coefficients recover B, J, Q successively. This is the fixed block-pattern fraction, not necessarily the minimum physical bank census.

## Minimal interval types
Use Cauchy's joint inclusion-exclusion on disjoint inclusion-minimal closed intervals. Besides the earlier types (2-pair, 4-crossing, 6-connected matching, 3-exceptional block), the third order adds:
- connected pair-only matching on eight sites (27 patterns);
- one exceptional quadruple (one pattern);
- an exceptional triple and a pair on five sites (five patterns: pair is a nonadjacent pair on the five-cycle; either adjacency would leave a smaller closed interval).
For fixed placement of specified exceptional blocks and u pair blocks, the probability is binom(m,u)/binom(K,2u+v) before specifying pair patterns, where v is exceptional size. Multiply by K starts. The omitted types with u<=4 all have u+v>=5, giving O_B(K^-4). For larger u, use the inverse-binomial bound from Cauchy starting at 5; its sum is O_B(m^-5), again O_B(K^-4) after K placements. Take the smaller closed interval shore first; all short minimal events are disjoint. The eight-site count is a literal enumeration of all 105 matchings, requiring no proper closed circular subinterval; 27 pass. The pure pair counts of sizes 2,4,6,8 are 1,1,4,27.

## Coefficient extraction
For earlier types, let r,t,u,s count lengths 2,4,6,3 respectively. Put P=r+2t+3u, D-j=r+3t+5u+2s=V. Their exact unsigned joint term, after factoring K^(-t-2u-2s), is
```
[4^u 6^s (J)_s/(r! t! u! s!)]
 prod_(i=0)^(P-1)(1-(B+2i)/K) / prod_(i=1)^V(1-i/K).
```
Its sign is (-1)^(r+t+u+s). Write A_h=Σ_(i=1)^V i^h - Σ_(i=0)^(P-1)(B+2i)^h. The first four expansion coefficients of the ratio are
```
1, A1, (A2+A1²)/2, (2A3+3A1 A2+A1³)/6.
```
For each t+2u+2s<=3 take the coefficient of order 3-t-2u-2s, multiply by the signed factorial multiplier, and sum over r against (-1)^r/r!, normalized by e^-1. The normalized moments of r^0,...,r^6 are (1,-1,0,1,1,-2,-9), obtained from falling factorial moments at -1. The earlier types thus yield
```
-963/16 + 27 + 51B/8+(7/2)binom(B,2)+binom(B,3) -(6B-9)J.
```
Each of the three new weight-three types needs only its leading term and sums the independent pair factor to e^-1. Their signed contributions normalized by e^-1 are -27, -24Q, -30J respectively (4! for a named quadruple, 3!*5 for a named triple with a crossing pair). Add them to obtain C3 above. Repeated or joint new-type events start at order four unless the other event is an adjacent pair (already summed). The same Bonferroni truncation with R=ceil(8 log K/log log K) and polynomial Taylor remainder O_B((1+r)^8/K^4) justifies the expansion; factorial summation keeps the error O_B(K^-4).

For a mechanical check of the algebra:
```js
function fact(n){let a=1;for(let i=1;i<=n;i++)a*=i;return a}
function expectation(fn,d){let a=Array.from({length:d+1},(_,r)=>fn(r)),s=0;for(let j=0;j<=d;j++){s+=(-1)**j*a[0]/fact(j);a=a.slice(1).map((v,i)=>v-a[i])}return s}
function cp(r,B,t,u,s,k){let P=r+2*t+3*u,V=r+3*t+5*u+2*s,A=[0,0,0,0];for(let j=1;j<=3;j++){for(let i=1;i<=V;i++)A[j]+=i**j;for(let i=0;i<P;i++)A[j]-=(B+2*i)**j;}return [1,A[1],(A[2]+A[1]**2)/2,(2*A[3]+3*A[1]*A[2]+A[1]**3)/6][k]}
function third(B,J,Q){let v=0;for(let t=0;t<=3;t++)for(let u=0;u<=(3-t)/2;u++)for(let s=0;s<=(3-t-2*u)/2;s++){let k=3-t-2*u-2*s;let c=(-1)**(t+u+s)*4**u*6**s/(fact(t)*fact(u)*fact(s));for(let i=0;i<s;i++)c*=J-i;v+=c*expectation(r=>cp(r,B,t,u,s,k),2*k)}return v-27-24*Q-30*J}
for(let B=0;B<=12;B++)for(let J=0;3*J<=B;J++)for(let Q=0;3*J+4*Q<=B;Q++){const a=-963/16+51*B/8+7*B*(B-1)/4+B*(B-1)*(B-2)/6-(6*B+21)*J-24*Q;if(Math.abs(third(B,J,Q)-a)>1e-8)throw Error('coefficient')}
```
The ratio expansion and polynomial moments are exact algebra; this finite numerical loop is only a check.

## Three archival bridges
- [Odd chord-bank adjacent-crossing bridge involution](https://github.com/eliottcassidy2000/math/blob/fd54a559dd4ee85d43db743d515bfed899dee28e/research/gilbreath-odd-chord-bank-census-adjacent-crossing-bridge-involution.md) separates connected chords from bridge-split consecutive blocks. Here the eight-site irreducible count is the relevant local correction, rather than every possible pairing.
- [June quartic LRC cap audit](https://github.com/eliottcassidy2000/math/blob/fd54a559dd4ee85d43db743d515bfed899dee28e/07-reflections/the-cap-is-a-phi4-field-theory-and-the-quartic-marks-the-hard-row.md) observed a finite fourth cumulant distinguisher of a hard row. Here the distinct quartic-block observable first occurs at third inverse-size order, without claiming equivalence with the field-theory model.
- [June moment/cumulant law verification](https://github.com/eliottcassidy2000/math/blob/fd54a559dd4ee85d43db743d515bfed899dee28e/04-computation/moment_cumulant_law_verify_macmini.py) separates classical, free and necklace inversion. Here noncrossing hull events are counted by a classical signed factorial sum of literal disjoint obstructions; the two kinds of combinatorics have distinct roles.

No prime-only or global Gilbreath conclusion.
