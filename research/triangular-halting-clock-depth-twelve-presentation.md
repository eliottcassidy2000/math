# A length-twelve presentation brings the minimum-order law down to depth 12

In the two marked letters of the triangular clock, the minimum-model formulas hold for **every L≥12**. First the pure factors give an elementary [analytic cutoff 20](https://github.com/eliottcassidy2000/math/blob/main/research/triangular-halting-clock-parity-cutoff-twenty.md). A shorter presentation now makes the remaining window a finite exact calculation over lattice ideals, not over all groups.

## Present the shared six-phase walk instead of the two factors

Write a_i=b^i a b^(-i). The group has this presentation:
```
b⁶ = 1;
[a₀,a₁]=[a₀,a₂]=1;
a₀ a₁² a₂² a₃=1.
```
The last relation in the supplied letters is a b a² b a² b a b^(-3), of length 12. The commutators have lengths 8 and 12. For the proof, the three translations a₀,a₁,a₂ are a Z-basis of Z×Z[ζ] (the columns (1,1,0), (−1,0,1), (1,−1,−1) have determinant one). The action of b on this basis has polynomial (X+1)(X²+X+1)=X³+2X²+2X+1, giving the exact recurrence. Conversely the two commutators and a conjugate make the first three translations commute. The recurrence in both directions makes their group normal under b, so every word has form a₀^i a₁^j a₂^k b^l with 0≤l<6. In the actual clock these normal forms are distinct by the basis calculation. This proves the presentation and forces every depth-L model, L≥12, to be a true quotient of the nonhalting seed.

## Eight remaining depths

In any competing model the rotation order m≥L−5 and hexagonal minimum h≥L−5−(L mod 2), by the short pure witnesses. At L≥12 we have m≥7 and h≥7 (at L=12, h≥7), so both quotient factors survive with order exactly 6m(h²−hy+y²). This follows from disjoint centers and the fact that the small nonzero commutator vector ζ−1 cannot lie in the ideal. Rotate a generator to h+yζ, 0≤y≤h. Any model beating the proposed answer must have order at most that answer, giving a finite search in m,h,y. Generate signed address states (j,d,x,y) by breadth-first search in the supplied generators, where j is b-phase mod six, d the dihedral displacement, and x+yζ the lattice displacement. A state with j=0 is killed exactly when d is divisible by m and both coordinates of (x+yζ)·conjugate(h+y₀ζ) are divisible by the ideal norm. This quotient test checks every nonidentity through the requested depth. The displayed replay finds exactly the two conjugate minimizing ideals for each L=12,…,19, with model orders
```
2058, 2340, 4104, 4536, 7194, 7812, 11544, 12384.
```
At depth below twelve the short presentation no longer bounds the search by genuine quotients; no minimal cutoff claim for all finite marked models is made.

```js
const step=[[1,0],[0,1],[-1,-1]],R=19;
const states=[[0,0,0,0,0]],seen=new Set(["0,0,0,0"]),rel=[];
for(let i=0;i<states.length;i++){
 const [j,d,x,y,l]=states[i];
 if(!j&&(d||x||y))rel.push([d,x,y,l]);if(l===R)continue;
 const [u,v]=step[j%3],s=j%2?-1:1;
 for(const z of [[(j+1)%6,d,x,y],[(j+5)%6,d,x,y],[j,d+s,x+u,y+v],[j,d-s,x-u,y-v]]){
  const k=z.join(",");if(!seen.has(k)){seen.add(k);states.push([...z,l+1])}
 }
}
for(let L=12;L<=R;L++){
 const max=L%2?1.5*(L-3)*(3*(L-6)**2+9):1.5*(L-5)*(3*(L-4)**2+4);
 const low=L-5-(L%2),best=[];
 for(let m=L-5;6*m*Math.ceil(3*low*low/4)<=max;m++)
 for(let h=low;6*m*Math.ceil(3*h*h/4)<=max;h++)for(let y=0;y<=h;y++){
  const N=h*h-h*y+y*y,V=6*m*N;
  if(V>max)continue;
  if(rel.some(([d,x,w,i])=>i<=L&&d%m===0&&(x*(h-y)+w*y)%N===0&&(w*h-x*y)%N===0))continue;
  if(V!==max)throw Error("smaller model");best.push([m,h,y]);
 }
 const m=L-(L%2?3:5),h=L-(L%2?6:4),d=L%2?3:2;
 if(JSON.stringify(best)!==JSON.stringify([[m,h,(h-d)/2],[m,h,(h+d)/2]]))throw Error("minimizers");
}
```

The structural gain comes from retaining a single marked lattice for both rails: its three consecutive perspectives are already a unimodular basis. The polynomial relation is the shared carry along that basis, and the finite test uses the actual Eisenstein norm rather than separate denominators. This is the tournament matrix perspective, the six-phase CRT mark, and the Ferrers lattice seam in a common frame.
