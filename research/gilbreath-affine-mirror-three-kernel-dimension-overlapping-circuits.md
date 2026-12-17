# Exact affine mirror counts with two overlapping kernel generators

[Euclid's circuit formula](https://github.com/eliottcassidy2000/abstract-structures/blob/4030be9431905710638708abfac7a3783d7c0eea/abstract-concepts/gilbreath-affine-mirror-walls-and-circuit-code-budget.md) treats direct sums of circuits. The first overlapping case also has an exact counting formula, though its all-rank minimum remains open here.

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
For d=4 this rules out a seven-active-bit overlapping flat below 22 reports (the nonoverlapping seven-bit minimum is 16). The sizes (1,1,1,d) and a balanced long cell attain the closed value (7(2^floor(d/2)+2^ceil(d/2))−12−(2^ceil(d/2)−2^floor(d/2)))/2. This is optimal in the finite check through d=15, but we do not assume it remains optimal for all d.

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
