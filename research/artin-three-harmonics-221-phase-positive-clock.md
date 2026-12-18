# A 221-phase exact clock improves the named three-line horizon

For the named spectral lines {0,δ,2δ}, the positive correlated horizon is at most **562π/(221δ)**. This improves the [33-phase upper bound](https://github.com/eliottcassidy2000/math/commit/b73928a86aa778b2146feb054533c85a83e5a928) of 28π/(11δ), using 30 atoms rather than 28. It does not claim the sharp unrestricted horizon. The [Fano construction](https://github.com/eliottcassidy2000/math/commit/5e60f6edec7f90f0043c5f5f9a1a701ba42f3e80) still needs fewer atoms.

Use ticks of duration 2π/(221δ). Put mass w_j uniformly on the distinct permutations of the j-th barycentric triple:

    (0,115,166), (45,46,190), (93,94,94),
    (0,119,162), (46,46,189), (0,117,164).

Each triple sums to 281, including the unused-time port. The exact w_j are Cramer's ratios, with right-hand side (3,0,0,0,0,0) and the column corresponding to phases a,b,c given by
```
(3, sum cos a, sum sin a, sum cos 2a, sum sin 2a,
 cos(a−b)+cos(a−c)+cos(b−c)).
```
All seven determinants (one denominator plus six numerators) are strictly positive, as certified below. The weights sum to one and are approximately (.00940447,.17630524,.14286687,.48606625,.18455684,.00080032).

Every off-diagonal multiplier for the named lines vanishes. Under the common budget, subtracting the minimum of the three frequency names changes only the overall phase. In the two-level case, a singleton or its complement carries the difference, either 1 or 2; the four sine/cosine rows give cancellation. In the three-level case, permutation symmetry and the fixed sum reduce the moment to a phase factor times E exp(i(a−c)), which is real by swapping the two ports. It is exactly the last row divided by 3. Hence there are no other read constraints.

## Reproducible exact sign test

Each entry is represented to fixed-point scale U=10^30. Machin's identity and 35 alternating terms give an error <701/U in pi (truncation tails are <1/U, and there are fewer than 700 units of integer divisions). After angle reduction the angle error is <702/U and the true argument has magnitude at most pi. Taylor remainders after term 35 are <1/U. The term updates after the first have multiplier at most one in magnitude, so at most one unit per update accumulates; derivative bounds add at most the angle error. Summing at most three trigonometric values and including the rational constant, each normalized matrix entry differs by <10^-24 from the exact one. With entries bounded in magnitude by 4, the six-factor permutation expansion then bounds each determinant error by 6!·6·4^5·10^-24 < 10^-9. Therefore the integer comparisons below certify exact signs independently of floating point. The console decimals are only supplementary.

```js
const M=221,L=281;
const pts=[[0,115,166],[45,46,190],[93,94,94],[0,119,162],[46,46,189],[0,117,164]];
const U=10n**30n;
function atanInv(a){let s=0n;for(let j=0;j<35;j++){let term=U/(BigInt(2*j+1)*a**BigInt(2*j+1));s+=(j%2?-term:term);}return s;}
const pi=16n*atanInv(5n)-4n*atanInv(239n);
function cis(k){k=((k%M)+M)%M;if(k>Math.floor(M/2)) k-=M;
const x=2n*pi*BigInt(k)/BigInt(M);
let a=U,b=x,c=a,s=b;
for(let j=1n;j<=35n;j++){a=-a*x*x/(U*U*(2n*j-1n)*(2n*j));b=-b*x*x/(U*U*(2n*j)*(2n*j+1n));c+=a;s+=b;}
return [c,s];}
const cols=pts.map(p=>{if(p.reduce((a,b)=>a+b)!==L)throw Error();
let v=[3n*U,0n,0n,0n,0n,0n];for(let x of p){let [c,s]=cis(x),[d,t]=cis(2*x);v[1]+=c;v[2]+=s;v[3]+=d;v[4]+=t;}for(let ij of [[0,1],[0,2],[1,2]])v[5]+=cis(p[ij[1]]-p[ij[0]])[0];return v;});
function det(cols,r=0){if(!cols.length)return 1n;
return cols.reduce((a,v,j)=>a+(j%2?-1n:1n)*v[r]*det(cols.filter((_,i)=>i!==j),r+1),0n);}
const vals=[det(cols),...cols.map((_,i)=>det(cols.map((v,j)=>i===j?[3n*U,0n,0n,0n,0n,0n]:v)))];
if (vals.some(x=>x<=U**6n/10n**9n)) throw Error(vals);
console.log(vals.map(x=>Number(x)/Number(U**6n)));
```

## Archive links

- [Petersen's square and two golden friezes](https://github.com/eliottcassidy2000/math/commit/31b2eb1caf1e510da80d2477b06b557cd2888118): six direct contacts and three marked returns is a precedent for distinguishing a mixed return from the single-port reads.
- [Aliquot divisor-shape replay](https://github.com/eliottcassidy2000/math/commit/a916c02400610a02810785ddf61e97575c8bfc9b): retain an exact integer certificate for a sign even when its discovery used a different representation.
- [Five-piece cube, cubic quadrature and Zeckendorf pyramid](https://github.com/eliottcassidy2000/math/commit/28e4bd43508d3d4af01fad7938d0f8dcda1eedbb): the orbit weights form a positive quadrature for this trigonometric basis, not a simplex tiling or equidecomposition.

This only improves the finite clock for a named spectrum; it neither locates a divisor nor proves an Artin statement.
