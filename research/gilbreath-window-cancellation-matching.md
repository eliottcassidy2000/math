# Exact cancellation budget for the whole Lucas window polynomial

**Proved.** For one band length with arbitrary literal-one blockers and existing zero projections, the cheapest additional literal-zero projection that kills the *whole* interval polynomial is a bipartite vertex cover after removing forced sites. The unweighted minimum takes linear time in the tape width, without constructing the potentially dense graph. It can grow linearly even when two zeros already collide one pair of windows, the distinction left by [the lowest-Lucas-bit collision bound](https://github.com/eliottcassidy2000/abstract-structures/commit/c8db9900b582cac22111a3daa607fd84ae3b2dbc).

## Second moments determine every coefficient

Delete windows meeting a literal 1. The allowed starts are any ordered set J (the proof does not need the Lucas description after filtering). Project away existing fixed zeros. The remaining variables have their original order, and each projected monomial is still an interval or the empty product. Write its XOR polynomial as F, and use centered variables y_i=1+z_i. Then:
- The constant term of F(1+y) is |J| mod 2.
- The linear coefficient for i is the parity of the number of windows covering i.
- The quadratic coefficient for i<j is the parity of the number covering both.

No higher order is needed for vanishing. On the surviving coordinates write C(i,j) for the parity of the number covering both endpoints (C(i,i) is the linear coefficient). A nonempty projected interval [u,v] has original coefficient
`C(u,v)+C(u-1,v)+C(u,v+1)+C(u-1,v+1)`, taking the out-of-range values to be zero. This is ordinary two-dimensional endpoint inversion; it also works for u=v. The empty coefficient is then the constant evaluation at all z=1 minus the recovered nonempty coefficients. Thus zero constant and zero first and second centered coefficients imply F=0. Further projecting a site to literal zero means setting its z_i=1, equivalently y_i=0, so it merely deletes the incident centered coefficients; it cannot alter one supported entirely on kept sites.

## The exact graph and the greedy matching

If |J| is odd, no amount of additional zero projection kills F. Otherwise every site with odd single coverage is compulsory for deletion. On the remaining sites join pairs of odd joint coverage. A zero set kills F **iff** it contains the compulsory sites and covers the edges of this graph. Weighted and prohibited deletions can be handled by a weighted cover; this does not conflate a zero projection with feasibility of a separately prescribed odd parity there.

At a site i, the starts covering it have consecutive indices [l_i,r_i) in sorted J, with both endpoints nondecreasing in i. Its count is even on the remaining sites, so l_i and r_i have the same parity, defining a class. For i<j, the joint coverage count is max(0,r_i-l_j), which is odd exactly when the two index intervals overlap and their classes differ. This is a bipartite graph with endpoint-monotone orders on the two shores. König's theorem gives minimum cover size equal to maximum matching size.

Find that matching by comparing the first remaining interval of each class. If one ends before the other starts, discard it; it cannot match a later interval of the other class. If they overlap, match them. An optimal matching can always be made to use this earliest pair: if both were matched elsewhere, the two opposite partners overlap each other because both endpoints are nondecreasing on each shore, and an exchange preserves cardinality. If one is unmatched, replace its other's edge by the earliest pair. Both lists are swept once. Prefix sums filter the original literal-one blockers, and two monotone pointers give l_i,r_i; hence O(n) word operations to compute the exact unweighted cost.

## Example family: one collision is far from cancellation

Take n=2^w+1, band length 2, and only literal 1 at site 1, for w>=2. All starts are initially allowed because n-2=2^w-1 has every lower bit set. The surviving windows are the consecutive edge intervals of the path on sites 2 through 2^w. Both endpoints are compulsory deletions. After their removal the odd joint-coverage graph is the interior path, giving the exact minimum **2^(w-1)**. It is achieved by deleting all even sites of the path. This choice is compatible with alternating parity of that band and the literal 1, so the example is not an artifact of seeking zeros at odd sites. A single collateral collision needs only two zeros. For n=9, the minimum is four; {2,4,6,8} works, and the compulsory pair {2,8} plus disjoint edges {3,4},{5,6} certifies optimality.

Checked 18434 length/blocker cases through n=10 against exhaustive zero subsets. This solves a projection optimization inside the fixed-height cone, not the prime-wide cap entry or Gilbreath.

```js
function killZero(n,a,ones,zeros=[]){
 const O=new Set(ones),Z=new Set(zeros),starts=[];
 const P=[0];for(let i=0;i<n;i++)P.push(P[i]+Number(O.has(i)));for(let j=0;j<=n-a;j++)if((j&(n-a))===j&&P[j+a]===P[j])starts.push(j);
 if(starts.length&1)return {cost:Infinity,starts};
 const C=[],D=[[],[]];let l=0,r=0;
 for(let i=0;i<n;i++){
  while(l<starts.length&&starts[l]+a<=i)l++;
  while(r<starts.length&&starts[r]<=i)r++;
  if(O.has(i)||Z.has(i))continue;
  if((l^r)&1)C.push(i);
  else if(l<r)D[l&1].push([i,l,r]);
 }
 let j=0,k=0,M=[];while(j<D[0].length&&k<D[1].length){const x=D[0][j],y=D[1][k];
  if(x[2]<=y[1])j++;
  else if(y[2]<=x[1])k++;
  else{M.push([x[0],y[0]]);j++;k++;}
 }return {cost:C.length+M.length,starts,C,D,M};
}
```
