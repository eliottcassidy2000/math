# Higher-fold residue lifting requires the saturated zero lattice

The [conditional Dickson lift for fixed gap shapes](https://github.com/eliottcassidy2000/math/blob/294f43b566cbf3c93c3ac83966e65af0636c5d0f/research/gilbreath-dickson-lift-of-full-sign-cubes.md) separates wheel admissibility from shape feasibility. There is an exact feasibility criterion for **an arbitrary finite full sign word**, including zero comparisons, together with congruences on all half-gaps. In particular a naively reduced zero matrix can accept a residue that no integer gap shape can realize.

## Exact lattice criterion

Fix n positive half-gaps and a desired comparison sign at every entry of their finite absolute-difference triangle. Proceed level by level on formal linear forms. Start with the n coordinate forms. For each comparison subtract the left form from the right one. At a nonzero sign, multiply this difference by the desired sign to define the next form and require the resulting form to be strictly positive. At a zero sign, record the difference as an equality and set the next form to zero. Let V be the real kernel of the equality rows, let Λ=V∩Z^n, and let C be the set in V satisfying all strict inequalities, including positivity of the initial gaps. This is exactly the specified fold chamber, by induction one comparison at a time.

For any positive integer modulus M, a fixed half-gap residue vector v∈(Z/M)^n is realized by positive integer half-gaps with this full sign word **iff** C is nonempty and v belongs to the image of Λ modulo M. Indeed necessity is direct. If C is nonempty, V is rational and the strict inequalities are open relative to V, so C contains a rational point and therefore a positive integer vector w by rescaling. Choose z∈Λ lifting v. Then z+tMw lies in C for every sufficiently large integer t, since its equalities hold and each strictly positive test is eventually dominated by the term from w. This puts all higher folded residues under control too: on a fixed sign chamber every row is a fixed linear map, so its residue is determined by v.

To compute the image, use an integer Smith reduction on the equality-row matrix, or equivalently replace its row space by the saturated integral row lattice before reducing modulo M. In Smith coordinates some entries must vanish **as integers**; their residues must therefore be zero even if the unreduced diagonal entries have a factor in common with M. Merely asking that the original rows vanish modulo M is weaker.

## A six-gap parity obstruction

At the half-gap word (2,2,3,5,1,1), the signed first through fifth comparison rows are
```
0++-0 / +++- / 0++ / ++ / 0.
```
Writing these exact zeros as rational linear forms gives the four equalities with rows
```
(-1,1,0,0,0,0),
(0,0,0,0,-1,1),
(0,2,-3,1,0,0),
(0,2,-7,3,2,0).
```
The last row minus three times the third gives twice the integer relation −2x₂+x₃+x₅=0. The half-gap residue vector (0,0,0,0,1,1) satisfies all four displayed rows modulo two but not this saturated relation. Its raw prime residue path modulo four, starting at 1, uses only 1 and 3: odd prime residue compatibility does not fix the obstruction. The chamber itself is nonempty, as the displayed positive half-gap word shows.

## Conditional lift to consecutive primes

Suppose the criterion holds and the raw cumulative increments 2v_i admit a starting residue modulo M making every prescribed prime position a unit. Fix one positive integer solution. Multiply all gaps by L congruent to 1 modulo M and divisible by every prime at most n+1 not dividing M. This preserves the signs, half-gap residues, and folded residues. For primes dividing M, the starting residue leaves all selected offsets units. Other small primes see one offset class and primes beyond n+1 cannot be covered by n+1 offsets. The resulting prime constellation is admissible. Finally, for every skipped offset use a different prime larger than the total span, with the base integer in the residue that makes that skipped offset composite. Together with the starting residue modulo M this is a CRT progression. The selected affine forms remain admissible in that progression, since none of the newly assigned primes can divide a selected value. Dickson's conjecture yields infinitely many simultaneous prime tuples, consecutively ordered because every skipped offset is composite for sufficiently large inputs.

This is a conditional realization theorem for fixed, lattice-feasible finite chambers. It supplies no uniform start bound, no actual-prime density, and no proof of Dickson or Gilbreath. The saturated-lattice obstruction is unconditional.

## Odd-prime obstructions

The defect is not confined to parity. These explicit nonempty sign chambers reject naive modular witnesses at p=3,5,7 even though all prescribed prime residues are units. For each half-gap seed, generate the nonidentically-zero equality rows in layer order as above, and call them E_j. The vector c below gives an integer combination of rows divisible by p. The divided row f=Σ c_j E_j/p vanishes on the real chamber but its dot product with the modular witness v does not vanish.
```
p   half-gap seed                  c                       v                       initial prime residue
3   (7,7,4,11,11,12,10,8)          (0,0,0,1,1)             (0,0,1,0,0,0,0,0)       2
5   (10,10,1,3,3,10,2,9,6,7,6)    (0,0,0,3,2,2,4,2,1)     (0,0,0,0,0,0,4,4,0,1,0) 1
7   (6,7,8,2,2,10,4,7,7,6)        (0,0,0,1,5,0,1)         (1,4,0,1,1,0,0,0,0,0)   1
```
A direct replay, using only integer differences, is:
```js
const tests=[
 [3,[7,7,4,11,11,12,10,8],[0,0,0,1,1],[0,0,1,0,0,0,0,0],2],
 [5,[10,10,1,3,3,10,2,9,6,7,6],[0,0,0,3,2,2,4,2,1],[0,0,0,0,0,0,4,4,0,1,0],1],
 [7,[6,7,8,2,2,10,4,7,7,6],[0,0,0,1,5,0,1],[1,4,0,1,1,0,0,0,0,0],1]
];
function rows(h){
 let v=h,y=h.map((_,i)=>h.map((_,j)=>+(i===j))), E=[];
 while(v.length>1){
  const w=[],q=[];
  for(let j=1;j<v.length;j++){
   const d=v[j]-v[j-1], A=y[j].map((z,i)=>z-y[j-1][i]);
   if(!d&&A.some(Boolean)) E.push(A);
   w.push(Math.abs(d)); q.push(A.map(z=>z*Math.sign(d)));
  }
  v=w;y=q;
 }
 return E;
}
for(const [p,h,c,v,start] of tests){
 const E=rows(h), dot=(a,b)=>a.reduce((s,z,i)=>s+z*b[i],0);
 if(E.length!==c.length||E.some(A=>dot(A,v)%p))throw Error('naive kernel');
 const raw=h.map((_,i)=>dot(c,E.map(A=>A[i])));
 if(raw.some(z=>z%p)||! (dot(raw.map(z=>z/p),v)%p))throw Error('saturation');
 let r=start; for(const d of v){r=(r+2*d)%p;if(!r)throw Error('wheel');}
}
```
These are synthetic shape obstructions. The related [actual-prime chamber at p=3](https://github.com/eliottcassidy2000/math/blob/416d306837b54d5668725212a6eed26c4bf77840/research/gilbreath_signed_chambers_saturated_wheel_and_conditional_prime_lift.md) confirms that unsaturated reductions can also misclassify the residue variants of a chamber already observed on primes.
