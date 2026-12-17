# Both branch-12 double-square chord pairs admit every deeper ternary seed address

For the two [live double-square conics](https://github.com/eliottcassidy2000/abstract-structures/blob/283a3bff00966899814991b87300f22fbb654689/research/collatz-first-thirteen-global-double-square-chord-pair-classification.md) at landing pairs (5,13) and (12,13), keep **any already realized finite dyadic seed address** within branch 12. There are still infinitely many positive double-square seeds in **every** further ternary refinement of that branch. This is stronger than local solvability: it is an exact register on each existing integral ray. It does not say that a common fresh-join cylinder for either pair has already been found.

## A two-digit normalization of the Pell clock

Write x for the seed and x₀=1019+512·3^14·12, S=8192·3^14. The two conics have D=125995 and D=23765110 respectively. On both, X=Aα with A=27875 and Y=sβ, where α and β are the two square-chord roots and s=80 or 5 respectively. The retained chords are units modulo 3 at the marked seed, as are A and s, so X and Y are units. The first square equation gives x=(mX²/A²−b)/a, with a=113 or 10657, both units modulo 3.

The fundamental positive norm-one units have continued-fraction periods 162 and 1008. Negate the second if necessary so that the scalar coefficient is 1 mod 3. The resulting unit G=a₀+b₀√D reduces to (1,72) and (1,18) mod 81, respectively. In particular v₃(b₀)=2. For any nonzero integer j, if G^j=a_j+b_j√D, then
`v₃(b_j)=2+v₃(j),     v₃(a_j−1)=4+2v₃(j).`
Cubing adds exactly one to the imaginary valuation, since its coefficient is 3a_j²b_j+D b_j³ and the first term dominates. Powers coprime to 3 preserve the imaginary valuation by binomial expansion (inverses change its sign). The scalar identity follows from the norm and a_j+1 being a unit.

On an existing marked ray, between exponents k and l the change in X is
`(a_(k−l)−1) X_l + D b_(k−l) Y_l.`
The second term has strictly smaller valuation. Moreover X_k+X_l is a unit since X is unchanged mod 3. Applying the seed formula proves the exact identity
`v₃(x_k−x_l)=2+v₃(k−l).`
The raw unsigned seed has period 3^max(0,j−2) mod 3^j on these rays; at any given precision it visits every lift of its fixed class mod 9.

## Keeping integrality and the same dyadic address

The non-3 factors in the full marking modulus a·S·A²·s, including any further dyadic precision, are powers of 2, 5, 223 and a (113 or 10657). Each odd factor's prime is ramified in its respective D. Mod such a prime p the norm-one group has order 2p, and lifting to prime powers adds only p-power factors. At 2 the ring mod 2 has at most two units and the lift adds only powers of 2. Hence a power G^R preserving *all* the non-3 marks can be chosen with R coprime to 3. If required, take R even for a positive real stride; this does not affect the valuation. The equations and divisibilities used in the [actual square witness replay](https://github.com/eliottcassidy2000/abstract-structures/blob/283a3bff00966899814991b87300f22fbb654689/research/collatz-first-thirteen-global-double-square-chord-pair-classification.md) then remain valid away from 3.

To retain x≡x₀ mod 3^14, restrict to exponents separated by R·3^12. Now v=(x−x₀)/S has exact difference valuation equal to the difference valuation of the new exponent indices. It visits every class once per 3^j indices at precision 3^j. Positive exponents in each such class give arbitrarily large positive square-chord seeds. All extra fixed dyadic conditions already shared by the starting seed can be kept when choosing R.

**Consequence for the reverse search.** On these two pairs the double-square requirement loses no additional ternary address on an already realized dyadic branch. If a pair of fresh reverse words has a common legal ternary residue, is compatible with that dyadic address, and is smaller on all sufficiently large lifts, the existing square-chord Pell family can realize both joins in the same seed. The present note provides the transport theorem, **not** a claim that such an ordinary overlap has been found. The excluded pairs, including 5–12 and branch-14 8–10, have no such transfer.

## Continued-fraction digit replay

```js
function normOne(D,M){
 let A=0n;while((A+1n)*(A+1n)<=D)A++;
 let m=0n,d=1n,a=A,C=[];
 do{m=d*a-m;d=(D-m*m)/d;a=(A+m)/d;C.push(a)}while(a!==2n*A);
 const L=C.length,N=L*(L&1?2:1);
 let p=1n,r=0n,q=0n,s=1n;
 for(let k=0;k<N;k++){const u=k===0?A:C[(k-1)%L];[p,r]=[(u*p+r)%M,p];[q,s]=[(u*q+s)%M,q];}
 return {L,U:[p,q]};
}
function mul(D,[a,b],[c,d],M){return [(a*c+D*b*d)%M,(a*d+b*c)%M]}
function power(D,a,k,M){let b=[1n,0n];while(k){if(k&1n)b=mul(D,b,a,M);a=mul(D,a,a,M);k>>=1n;}return b}
function val(x,p){if(x===0n)return "≥cap";let k=0;while(x%p===0n){x/=p;k++;}return k;}


for(const [D,L,b] of [[125995n,162,72n],[23765110n,1008,18n]]){
 const {L:l,U}=normOne(D,81n);
 const G=U[0]%3n===1n?U:U.map(x=>(81n-x)%81n);
 if(l!==L||String(G)!==String([1n,b]))throw Error("principal digit");
}
```
