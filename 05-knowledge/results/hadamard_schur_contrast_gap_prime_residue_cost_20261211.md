# The chosen Schur contrast has an exact prime-residue cost law

In the [complete four-prime proof](https://github.com/eliottcassidy2000/math/commit/95dae19cc69a33819c1782d9f6666fd75ab4a8b1), a chosen tensor box of corners is charged against R uniform residue sites. The cost can be computed from the gaps alone with no scan over the R sample sites. This gives exact monotone thresholds within each prime residue class, and handles several five-prime families below the general cutoff.

Work on the unit circle with fixed box corners c_j (denominator M), cyclic gap lengths g_j and gap midpoints m_j. Put b(x)=B₂({x})={x}²−{x}+1/6. For a grid phase t/R the sum of the R distances to the nearest corner is exactly

    R/4 ∑_j g_j²
       + [∑_j b(Rm_j−t) − ∑_j b(Rc_j−t)]/R.

For one gap the distance is a triangular tent with second derivative δ_left−2δ_mid+δ_right. Its Fourier series at the R-grid samples gives its integral g²/4 and correction [b(Rm−t)−(b(Rc_left−t)+b(Rc_right−t))/2]/R. The Fourier calculation follows directly from the distributional second derivative and the absolutely convergent Fourier series b(u)=∑_(m≠0)e^(2πimu)/(2π²m²). Summing over the gaps gives the formula since every endpoint appears twice. One can avoid even this Fourier step by summing the two arithmetic progressions up to the midpoint; they give the same quadratic Bernoulli terms.

The correction in brackets is piecewise linear in t: the quadratic pieces of the two equally sized sums cancel. Its minimum occurs at corner alignments as in the four-prime proof. Therefore the exact cost for fixed box is

    C(R) = αR + γ_(R mod 2M)/R,     α=∑g_j²/4.

Every γ≤0 because the correction has mean zero in t. Also γ≥−K/4 for K corners, because each Bernoulli difference is at least −1/4. This improves the crude trapezoid bound, uses no real-cell scan, and shows C(R) is strictly increasing within each residue class. A line sweep over the 2K corner/midpoint phase breakpoints computes the correction in O(K log K) arithmetic operations; the direct corner scan below is O(K²) and already independent of R. For large R, maximizing the continuous sum of squared gaps is the first selection criterion; the residue correction only breaks near ties.

## Five-prime examples

The following are sufficient thresholds for the terminal prime R (not claims that other supports below the threshold have aliases). Prime values at and above the threshold strip to the listed base by the chosen-contrast theorem. The [four-prime result](https://github.com/eliottcassidy2000/math/commit/95dae19cc69a33819c1782d9f6666fd75ab4a8b1) then gives the whole stable classification in those families.

| retained base | chosen steps | sufficient prime threshold |
|---|---|---:|
| 2,3,5,7 | 1,1,1,1 | 41 |
| 2,3,5,11 | 1,1,1,2 | 41 |
| 2,3,7,11 | 1,1,3,5 | 37 |
| 3,5,7,11 | 1,2,2,4 | 29 |
| 3,5,7,13 | 1,2,2,4 | 29 |
| 3,7,11,13 | 1,2,4,4 | 23 |
| 2,5,7,11 | 1,2,3,5 | 23 |

For large R use the residue-uniform lower bound αR−K/(4R), increasing in R. Between each prime threshold and the uniform integer threshold use the exact correction. All these comparisons are integer comparisons:

```js
function data(p,d) {
 const M=p.map(BigInt).reduce((a,b)=>a*b,1n), mod=(a,b)=>(a%b+b)%b;
 let C=[0n];
 p.forEach((q,i)=>{let v=BigInt(d[i])*M/BigInt(q);C=C.concat(C.map(x=>mod(x+v,M)));});
 C.sort((x,y)=>x<y?-1:x>y?1:0);
 const next=C.map((_,i)=>C[i+1]??C[0]+M), K=BigInt(C.length);
 const G=C.reduce((s,x,i)=>s+(next[i]-x)**2n,0n);
 const a=2n*M, P=x=>{x=mod(x,a);return x*(x-a);};
 function exact(q){
  let R=BigInt(q),low=null;
  for(const t of C){
   let v=C.reduce((s,x,i)=>s+P(R*(x+next[i]-2n*t))-P(2n*R*(x-t)),0n);
   if(low===null||v<low)low=v;
  }
  return R*R*G+low>4n*M*M*R;
 }
 function uniform(q){let R=BigInt(q);return R*R*G-K*M*M>4n*M*M*R;}
 return {exact,uniform};
}
const rows=[
 [[2,3,5,7],[1,1,1,1],41,43],[[2,3,5,11],[1,1,1,2],41,42],
 [[2,3,7,11],[1,1,3,5],37,38],[[3,5,7,11],[1,2,2,4],29,32],
 [[3,5,7,13],[1,2,2,4],29,31],[[3,7,11,13],[1,2,4,4],23,25],
 [[2,5,7,11],[1,2,3,5],23,27]
];
const prime=n=>{for(let d=2;d*d<=n;d++)if(n%d===0)return false;return n>1;};
for(const [p,d,from,to] of rows){
 const {exact,uniform}=data(p,d);if(!uniform(to))throw Error('uniform');
 for(let q=from;q<to;q++)if(prime(q)&&!exact(q))throw Error('terminal prime '+q);
}
```

In particular the first two rows retain the original radical-30 doublets on their certified five-prime towers. The other rows illustrate both odd and even alias-free endings. This is not a classification of all five-prime radicals.
