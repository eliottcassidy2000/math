# The chorded circle staircase and the prime/sevenfold signed-page seam

For the pictured right rectangle the blue diagonal b equals the radius R: both of the rectangle's diagonals have the same length, and the other runs from the circle center to its circumference. Thus a=R−x, c=R−y for the marked rectangle sides x,y. Adding the chord d between axial endpoints gives d=R√2, lying on x+y=R in the first quadrant. We study integer R and anchor the lattice chart on these two axes.

## A Gauss-circle identity with a chord reference

Let W(R) count integer x>y>0 with x+y>R and x²+y²≤R², and D(R)=floor(R/√2)−floor(R/2) count the corresponding diagonal points. The chord staircase (positive pairs with x+y≤R) has R(R−1)/2 cells. Every one is inside the circle. Four quadrants, the diagonal wall and the axes give the exact identity
`N(R)=2R²+2R+1+8W(R)+4D(R)`.
The familiar circle discrepancy N(R)−πR² is therefore 8 times the discrepancy in the half-weighted cap W+D/2 against ((π−2)R²−2R−1)/8. There is no improved error estimate here. The eight comes from folding the real lattice; boundary points do not all have eight-element orbits.

## Transport to the odd multiplication table

In the positive half-wedge chart (0<y<x<R, x+y>R), put S=x+y, v=x−y and P=xy. The circle test is exactly S²−2P≤R², or S²+v²≤2R². Thus the chord layer S together with the *integer* product is sufficient. To implement this in an odd modular table, one can retain r=P mod M and the quotient floor(P/M). Compare the [archived signed one-eighth wedge](https://github.com/eliottcassidy2000/math/blob/195ca804eb00ef9c769931b6907f80a21ad43132/05-knowledge/results/eighth_wedge_xor_octonion_schoenfeld_20261206/README.md), where wall signs and axes likewise must be marked.

The following holds for page modulus M=4R±1.

- If M is prime, S and the *oriented residue* r already determine the folded point. Indeed S fixes a monic quadratic z²−Sz+r over the field. Its roots are x,y modulo M, and the coordinates have unique lifts in [1,R−1]. This fails if the read instead identifies r with −r: at R=15, M=61, the pairs (11,9) and (14,6) have S=20 and opposite products 38 and 23 mod 61, while their squared norms 202 and 232 straddle 225.
- For every odd prime p≥53, let M=7p and R the integer with M=4R±1. There are opposite-circle-side points in the same chord layer with the same *oriented* product residue. Take S to be the nearest even integer to sqrt(2R²−p²) and v=p−7 or p+7; the coordinates are ((S+v)/2,(S−v)/2). They lie strictly inside the positive box: R≥92 and R/2≤p≤(4R+1)/7, so S>R and S+p+7< (4/3)R+4R/7+8+1/7<2R. Also S>p+7. The rounding perturbs S² by at most 2√2R+1<3R+1, while the smaller of the two changes in v² is 14p−49≥8R−51. Thus the smaller v is inside and the greater is outside. Their products differ by ((p+7)²−(p−7)²)/4=7p, so precisely one unit of quotient separates them.
- The archived [Chan–Pak prime/sevenfold witness](https://github.com/eliottcassidy2000/math/blob/195ca804eb00ef9c769931b6907f80a21ad43132/research/chan-pak-sevenfold-counts-refine-eight-board-orbit.md) realizes 827 and 5789 as directed Hamilton path counts. Using these same numerals as page moduli, the prime page has no collision. At 5789 (R=1447), the layer S=1872 contains (1346,526) and (1353,519), both with product residue 1738. Squared norms 2,088,392 and 2,099,970 bracket R²=2,093,809. Recovering the quotient separates them. The structural link is preserving a mark when collapsing a register; Hamilton counts themselves are invariant under relabeling.

The D4 action on the circle is not the perfect relabeling action in [Chan–Pak's tournament setting](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf). The GAUSS identity uses every positive cap site, while an actual Collatz orbit checks a distinguished sequence of sites on successive pages. This is an exact page-level first-side detector and a counterexample to a residue-only detector; it neither supplies a Collatz crossing nor settles either counting problem.

## Integer replay of the wedge identity and the exhibited pairs

```js
for(let R=1;R<=120;R++){
 let n=1+4*R,w=0,d=0;
 for(let x=1;x<=R;x++)for(let y=1;y<=R;y++)if(x*x+y*y<=R*R){
   n+=4;
   if(x+y>R){if(x>y)++w; if(x===y)++d;}
 }
 if(n!==2*R*R+2*R+1+8*w+4*d)throw Error(R);
}
for(let p=53;p<2500;p+=2){
 if(Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).some(q=>p%q===0))continue;
 const M=7*p,R=Math.round(M/4),S=2*Math.round(Math.sqrt(2*R*R-p*p)/2);
 const pts=[p-7,p+7].map(v=>[(S+v)/2,(S-v)/2]);
 const [[a,b],[c,d]]=pts;
 if(!(0<b&&b<a&&a<R&&0<d&&d<c&&c<R&&S>R&&a*b-c*d===M&&a*a+b*b<R*R&&c*c+d*d>R*R))throw Error(p);
}
```
