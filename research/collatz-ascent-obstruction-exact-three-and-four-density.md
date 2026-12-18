# Exact density of the minimal three- and four-ascent obstructions

Continuation of [the four-ascent compatibility theorem](https://github.com/eliottcassidy2000/math/blob/356311c88fbe9e80c71d2b6bd24b2be0ffbaf515/research/collatz-four-ascent-sharp-helly-marked-band-test.md). A marked rise forbids a terminal-phase arc of length δ=log₂(4/3), with start at a rotation read. In particular 2/5<δ<1/2. A set of marks is minimally incompatible if these arcs cover and no proper subset covers. This note counts such local phase obstructions, not actual Collatz periods.

**Result.** Among all triples of distinct marks in {1,…,L}, the fraction minimally incompatible tends to (3δ−1)². Among quadruples the fraction tends to (1−2δ)²(16δ−5). There is also an exact count for rational rotations on a complete denominator grid.

## Spacing volume

For n independent uniform starts, rotate the first named point to zero and order the others. The n circular gaps are uniform on their unit simplex, with density (n−1)!. A cover means every gap d_i≤δ. Removing a mark joins its two neighboring gaps, so a cover is minimal exactly when every consecutive gap sum exceeds δ.

For a triple, every cover is minimal since 2δ<1. Put x_i=δ−d_i. These are nonnegative with sum 3δ−1; their nonnegative simplex already satisfies x_i≤δ since 3δ−1<δ. Hence the volume fraction is (3δ−1)².

For four, put S=4δ−1, x_i=δ−d_i, u=x_1+x_2 and v=x_2+x_3. Both u and v lie strictly between S−δ and δ, by the neighboring-gap condition and its opposite. Nonnegative x_i then automatically satisfy x_i≤δ. Given u and v, the free x_2 ranges from max(0,u+v−S) to min(u,v), an interval of length
     
    min(u,v,S−u,S−v)= S/2 − max(|u−S/2|,|v−S/2|).
     
The square of admissible (u,v) has side w=1−2δ. Its mean maximum deviation is w/3, by direct integration of the maximum of two independent uniform absolute deviations. The change of variables has absolute determinant one. The simplex density is six, giving w²(3S−2w)=w²(16δ−5).

To transfer to Collatz ascent indices, the starts {q log₂(3/2)} are equidistributed: each nonconstant integer Fourier mode has a bounded geometric-sum numerator and a fixed nonzero denominator. Continuous approximation then gives weak convergence to length measure. The product empirical measure converges to independent uniform starts; requiring distinct indices removes O(1/L) of each fixed-size product. Cover/minimality boundaries have zero measure because they lie on finitely many spacing equalities. This is a local obstruction *density among prescribed index sets*, not an independence assumption about Collatz trajectories.

## Complete rational rotation: exact integer grid

For denominator q and a forbidden arc of length D/q with 2q/5<D<q/2, sweep a full coprime rational rotation. The phases are literally the q equally spaced starts. The exact counts among unordered marks are
     
    triples: (q/3) binom(3D−q+2,2);
    quadruples: (q/4) sum_{u,v=A}^B [1+min(u,v,S−u,S−v)],
        S=4D−q, A=3D−q+1, B=D−1.
     
Every positive integer spacing tuple has q labeled initial positions, and each unordered n-set has n choices of that position. The triple has 3D−q units of slack. At four marks the same substitution as in the volume proof now counts integer x_2 including both endpoints, giving the extra 1. Neighboring sums are strictly greater than D because equality still covers for the half-open convention. The formula gives exact rational phase-bank counts without sampling actual odd trajectories.

Three archive operations: [Paley Farey sweep](https://github.com/eliottcassidy2000/math/commit/66596aa16ab2a04f33aab0af10e512c8f2511ac9) keeps the cyclic order as phases change; [tetrahedral sphere exceptions](https://github.com/eliottcassidy2000/math/commit/7798cbbecb3b7ba431f014c52517a2c84720701a) counts the minimal four-mark obstruction rather than a generic failure; [ternary residual chambers](https://github.com/eliottcassidy2000/math/commit/0a19129982f42998dfb6f742a7db22308d2fd1de) motivates replacing blind enumeration by a chamber of exact coordinates. The actual transfer in this note is the spacing transform above.

## Exact finite replay (Node.js)

```js
const assert=require("node:assert/strict");
const delta=Math.log2(4/3),p3=(3*delta-1)**2,p4=(1-2*delta)**2*(16*delta-5);
let checks=0;
for(let q=5;q<=26;q++)for(let D=1;D<q;D++){
 if(!(2*q<5*D && 2*D<q))continue;
 const S=4*D-q,A=3*D-q+1,B=D-1;
 let F=0;
 for(let u=A;u<=B;u++)for(let v=A;v<=B;v++)
   F+=1+Math.min(u,v,S-u,S-v);
 const pred=[q*(3*D-q+1)*(3*D-q+2)/6,q*F/4],got=[0,0];
 function rec(a){
   if(a.length>=3){
     let g=a.map((x,i)=>(a[(i+1)%a.length]-x+q)%q);
     if(g.every(x=>x<=D)&&g.every((x,i)=>x+g[(i+1)%a.length]>D))got[a.length-3]++;
   }
   if(a.length===4)return;
   for(let t=(a.at(-1)??-1)+1;t<q;t++)rec([...a,t]);
 }
 rec([]);assert.deepEqual(got,pred);checks++;
}
console.log({checks,p3,p4});
```
