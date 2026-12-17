# Exact affine mirror counts with two overlapping kernel generators

[Euclid's circuit formula](https://github.com/eliottcassidy2000/abstract-structures/blob/4030be9431905710638708abfac7a3783d7c0eea/abstract-concepts/gilbreath-affine-mirror-walls-and-circuit-code-budget.md) treats direct sums of circuits. The first overlapping case also has an exact counting formula, and the final section proves its all-rank minimum.

Write the defect as Hx=b, with zero columns removed, b≠0, and dim ker H=3. Let 1,v,w be a basis for the kernel and partition the coordinates into four cells by the two bits (v_i,w_i). If only three cells are nonempty, the evaluations of affine linear functions on those three distinct points of F₂² give all three bits independently. The kernel is the direct sum of the three cell indicators, so the previous circuit formula applies. Fewer than three cells contradict the dimension. In the genuinely overlapping case all four cells occur. Each nonzero kernel support is either the whole ground set or the union of two of those cells; all six two-cell unions occur. Thus a selected column set is independent exactly when it contains at most one entire cell.

Choose a solution x₀ and let n_i be the sizes of the four cells and s_i their weights in x₀. The solution supports are obtained by flipping an **even** subset of the cells. Within cell i, a fixed solution support has 2^(n_i−s_i)−1 partial supersets and one full superset, with s_i replaced by n_i−s_i if flipped. Put
```
B_i = 2^s_i + 2^(n_i−s_i) − 2,
D_i = 2^(n_i−s_i) − 2^s_i.
```
The **exact report count** is
```
(Π_i B_i + Π_i D_i)/2 + Σ_i Π_(j≠i) B_j .
```
The first term counts independent supersets with no full cell, filtering the flips by even parity. In the term for full cell i its flip bit is determined by the others, giving the triple product. A set counted this way is independent and contains precisely one solution support, so no double counting is possible. This is the same parity filter as a [fixed-weight reserve enumerator](gilbreath-pascal-reserve-fixed-original-weight-law.md), but applied to allowed column supersets, not to an assumed random tape.

For the minimum over cosets at fixed sizes and fixed unordered pairs {s_i,n_i−s_i}, choose the sign of the product of the D_i to be negative whenever it is nonzero. If all cell groups are monochromatic, that sign chooses the odd four-cell pattern and the coset is nonzero. If a group is mixed, the coset is nonzero regardless of orientation. The expression is invariant under the original even flips; choosing the negative sign in the minimization is allowing a different marked affine flat, not relabeling a fixed one.

Enumerating cell sizes summing to d+3 and s_i up to floor(n_i/2) then gives the following exact minima in the **overlap sector**, where d is the codimension:
```
d:      1   2   3   4   5   6   7   8
min:    4   8  14  22  34  50  74 106
```
For d=4 this rules out a seven-active-bit overlapping flat below 22 reports (the nonoverlapping seven-bit minimum is 16). The sizes (1,1,1,d) and a balanced long cell attain the closed value (7(2^floor(d/2)+2^ceil(d/2))−12−(2^ceil(d/2)−2^floor(d/2)))/2. The finite check through d=15 suggests the all-rank formula proved below.

```js
function minimum(d){
 let best=Infinity;
 for(let a=1;a<=d+3;a++)for(let b=a;b<=d+3;b++)for(let c=b;c<=d+3;c++){
  let e=d+3-a-b-c;if(e<c)continue;
  const n=[a,b,c,e];
  for(let i=0;2*i<=a;i++)for(let j=0;2*j<=b;j++)for(let k=0;2*k<=c;k++)for(let l=0;2*l<=e;l++){
   const s=[i,j,k,l], x=n.map((v,h)=>2**s[h]+2**(v-s[h])-2);
   const y=n.map((v,h)=>Math.abs(2**s[h]-2**(v-s[h])));
   const prod=x=>x.reduce((r,v)=>r*v,1);
   const count=(prod(x)-prod(y))/2+x.reduce((r,_,h)=>r+prod(x.filter((_,j)=>j!==h)),0);
   best=Math.min(best,count);
  }
 }
 return best;
}
```

This is a fixed binary reflection result. It does not say which defect masks actual prime tails realize.

## All-rank minimum: a two-site compression

The finite pattern above is in fact optimal in every rank. Denote its value by T_d; it is 7·2^(d/2)−6 for even d and 10·2^((d−1)/2)−6 for odd d. It satisfies T_d=2T_(d−2)+6. The census above supplies the bases d≤6.

In a minimum with a cell of size at least three containing both symbols, delete one zero and one one from that cell, leaving all four cells nonempty. The new affine target remains nonzero: a remaining mixed cell certifies this directly; if all remaining cells are monochromatic, the chosen negative sign of the D product before shortening becomes the same negative sign afterward. (If any D was zero, it remains zero and some remaining cell is still mixed.) The shortened quantities are B_i'=B_i/2−1 and D_i'=D_i/2. Let E be the product of the other three B's and J the sum of their pairwise products. The formula is affine in B_i,D_i, with B_i coefficient E/2+J, constant E, and D_i coefficient half the product of the other three D's. Thus old cost minus twice new cost is exactly 2J≥6. Induction gives at least 2T_(d−2)+6=T_d.

For d≥7 there must be a cell of size at least three. If there is no mixed long cell but some mixed size-two cell, its D is zero. In a monochromatic long cell, changing one bit strictly decreases B, and the vanished D product stays zero. This improves the cost, contradicting minimality. The only case left has all cells monochromatic. Even with favorable signs its cost is at least the sum of four triple products. By AM–GM this is ≥4(Π B_i)^(3/4)≥4·2^{3(d−1)/4}, because B_i=2^{n_i}−1≥2^{n_i−1}. At d≥7 this is ≥8·2^(d/2)>T_d. Thus the compressed case accounts for the minimum, completing the induction. Equality is attained by the stated singleton triple and balanced length-d cell. The argument determines the minimum value, not a uniqueness classification for its minimizers.
