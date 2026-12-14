# Four minimal two-jump repairs, all inside single orthants

The [physical 64-chamber integral-address fan](https://github.com/eliottcassidy2000/math/blob/56b1457156cce7de873a39a857b4143e68b21bec/research/ramanujan_gilbreath_depth_three_64_chambers_tournament_address_and_linear_defect.md) has [four rational quadratic directions missing](https://github.com/eliottcassidy2000/math/blob/9923c1feacd5ca5807ca818686f9910fa43805e9/research/gilbreath_depth_three_rational_quadratic_facet_defect_four_modes_20261214.md) after all linear marks and divided reads. Each missing basis value can be represented by a tuple supported inside one orthant, with precisely two radial jumps. One jump never supplies a new class. The [unique orthant-preserving minimum bisection](https://github.com/eliottcassidy2000/math/blob/d8a6bd3679ef2d5e4b8807719fc8e6a16668e540/research/gilbreath_64_physical_chambers_exact_edge_isoperimetry_20261214.md) into positive and negative middle-increment halves gives two **three-dimensional** spaces of half-supported classes in that **four-dimensional** quotient; they overlap in dimension **two**. Thus low cut width does not separate the quotient into independent memories.

This is rational and homogeneous of transverse degree two. It does not price integral torsion or imply a wall bound.

## The four marks

Number raw sign orthants by a three-bit mask, from the first increment as the low bit, and boundary rays by the cyclic list
\[
 (1,0,0),(2,1,0),(1,1,0),(0,1,0),(0,1,1),(0,1,2),(0,0,1),(1,0,1).
\]
Radial edge \(j\) joins the center to boundary ray \(j\) in that signed orthant. Use the primitive comparison forms and oriented moment jumps \(t_e q_l\) of the preceding quadratic calculation. All unlisted coefficients are zero.

| Raw sign orthant | Two radial edges and coefficients |
|---|---|
| \(+,+,+\) | \(0:-2,\ 3:1\) |
| \(-,+,+\) | \(0:-1,\ 7:1\) |
| \(+,+,-\) | \(3:-1,\ 7:1\) |
| \(-,-,-\) | \(0:-2,\ 3:1\) |

In every row each requested jump vanishes on its *outer* ray, and the two weighted moment evaluations at the center sum to zero. To get actual tuple values, set every outer-ray value to zero and integrate the center values around that octant's eight triangles. At every boundary edge midpoint set both sides to zero; at radial edge midpoints choose one value and set its neighbor by the jump. Take the unique quadratic interpolants and extend by zero on other orthants. A polynomial on any orthant edge vanishes identically when both ray values and its midpoint value vanish. Thus each mark is genuinely orthant-supported, not just a jump class with uncontrolled outside values. The exact matrix below checks the four columns increase the divided-jump rank from 24 to 28. Only two radial edges can carry a compatible one-edge jump (their two endpoint moments vanish), and both corresponding columns already belong to the divided image.

## Bisection test

Write \(B\) for the full return matrix, \(J\subset\ker B\) for the divided jump image, and \(U_H\) for the space of coordinates on edges inside one middle-sign half. It has dimension 24; the return rank there is 11. The exact check gives \(\dim(J+U_H)=38\). By applying \(B\) to that sum and using \(BJ=0\),
\[
 \dim((J+(\ker B\cap U_H))/J)=38-11-24=3.
\]
The explicit marks show the two half-supported images together span all four quotient dimensions. Therefore their intersection has dimension \(3+3-4=2\). Each half-supported jump extends to a tuple supported on that half: along a cut ray the incident triangles of the half form a contiguous arc, so integrate from zero and return to zero, then use midpoint interpolation as above. On a ray entirely within the half no boundary value is imposed. In particular the overlap is genuinely in the divided *quotient*, not an overlap of the jump supports.

The same tournament addresses support [a different spectral gap](https://github.com/eliottcassidy2000/math/blob/348c38f9592a5e1d246af04d7e51e954cdbdbf2a/research/gilbreath_64_physical_chambers_fourier_spectrum_20261214.md), and the [integral shelling](https://github.com/eliottcassidy2000/math/blob/4d5b7e1134e27eedc79127001bdade11417291c5/research/gilbreath_depth_three_integral_shelling_continuous_even_repair_20261214.md) measures the continuous algebra. Here the interface quantity is neither the edge cut nor the continuous generator count: it is the shared quotient after allowing the divided reads.

## Exact extension of the replay

Append this block to the JavaScript in the [158-dimensional calculation](https://github.com/eliottcassidy2000/math/blob/9923c1feacd5ca5807ca818686f9910fa43805e9/research/gilbreath_depth_three_rational_quadratic_facet_defect_four_modes_20261214.md#exact-integer-row-replay-of-the-rational-counts). It uses its exact integer row rank routine.
~~~js
// Append to the previous exact replay, in the same JavaScript scope.
const W=[[[0,0,-2],[0,3,1]],[[1,0,-1],[1,7,1]],[[4,3,-1],[4,7,1]],[[7,0,-2],[7,3,1]]];
const masks=E.map(e=>e.a.reduce((m,x,j)=>m+(x<0?2**j:0),0));
const ord=[1,3,0,2,1,3,0,2];
const index=(m,j)=>E.findIndex(e=>key(e.a)===key([0,1,2].map(k=>m>>k&1?-1:1))&&key(e.v)===key(base[j].map((x,k)=>m>>k&1?-x:x)));
const Z=W.map(w=>{
 const v=E.map(()=>0);
 for(const [m,j,c] of w){const k=index(m,j);if(k<0)throw Error('missing edge');v[k]=c;}
 if(B.some(row=>dot(row,v)))throw Error('not a return cycle');
 return v;
});
const D=E.map((e,i)=>J[i].row.map(v=>BigInt(J[i].ori*v)*(den/BigInt(J[i].den))));
const aug=(G)=>D.map((r,i)=>r.concat(G.map(g=>BigInt(g[i]))));
const unit=i=>E.map((_,j)=>+(i===j));
if(rank(aug(Z))!==28)throw Error('not independent');
const singles=E.flatMap((e,i)=>e.vals[0]===0&&e.vals[1]===0?[unit(i)]:[]);
if(singles.length!==2||rank(aug(singles))!==24)throw Error('single-edge modes');
for(const bit of [0,2]){
 const I=E.flatMap((e,i)=>(masks[i]&2)===bit?[i]:[]);
 if(I.length!==24||rank(B.map(r=>I.map(i=>r[i])))!==11||rank(aug(I.map(unit)))!==38)
   throw Error('half-cut ranks');
}
console.log('four local two-jump witnesses; one-jump image zero; each half spans three classes');
~~~
