# A fixed-exterior Moore-57 trade must replace at least 211 pairs

**Conditional result.** Two distinct saturated completions of the same labelled 2,800-vertex exterior replace at least **211 of 225 pairs**, so they share at most 14. This raises the [197-pair bound](https://github.com/eliottcassidy2000/math/commit/f21feb41042079d202a70c7247715ba60ce64b84). It is not a result about trades inside a single completed graph, and proves neither existence nor attainability at 211.

## An eight-point block has little room to hide

Fix an old changed endpoint packing $P$, of size 56. Its intersections with new changed endpoint packings are labeled blocks of a pairwise balanced design: each pair of points of $P$ must share one new endpoint, since it has no neighbor in common in the exterior. A common endpoint meets $P$ only once and cannot contribute. Thus $\sum_B |B|(|B|-1)=3080$. At every site of $P$ the local replication is $7,8,$ or $9$. A seven-contact site is on six size-nine blocks and on one distinguished eight block. Its mate is a six block; the size-nine opposite overlaps are zero, so all six units of the site's available opposite-overlap count come from its eight block. As in the 197 proof, each distinguished six mate uses only nine-contact sites, the mate blocks are disjoint, and no such mate site belongs to any distinguished eight block.

Write $a$ for the number of distinguished eight blocks in $P$ and $b$ for the number of size-nine blocks. Fix one distinguished eight block $B_0$. Let $q$ of its sites have seven contacts and $f$ have eight. The contribution of $B_0$ itself to the ordered-pair budget is 56. Every other block meets it in at most one site, so their charges at its different sites are disjoint.

- For each of the $q$ sites with seven contacts, the six other blocks are nines, charging $6\cdot72=432$.
- A nine-contact site has eight other blocks. If their sizes minus one are $z_i$, then $\sum z_i=48$ and $\sum z_i(z_i+1)\ge336$, with excess $\sum(z_i-6)^2$.
- An eight-contact site has seven other blocks, also with $\sum z_i=48$. The lower bound is $378$, with excess $\sum(z_i-6)(z_i-7)$.

In each of the last two cases every additional size-nine incidence costs at least two above that lower bound. A size-nine block not meeting $B_0$ costs 72 instead. The $a$ mate blocks are disjoint from $B_0$, are of size six, and are not size-nine blocks. Thus none of these charges overlaps the others, and
$$2744+96q+42f+30a+2\max(0,b-6q)\le3080.$$
In particular $q\le3$. For a proposed $q$, this inequality bounds $f$, hence forces a minimum number $8-q-f$ of nine-contact sites in that distinguished block. Across all distinguished blocks, these sites must come from the $h-6a$ nine-contact sites outside the mate blocks, where $h$ is the total nine-contact count in $P$. Any $j$ distinguished blocks with such demands $d_1,\ldots,d_j$ require at least $\sum d_i-\binom j2$ distinct sites, since two blocks intersect at most once. It is enough for this necessary test to check the sorted largest-demand prefixes.

## Additional budgets and global replay

The [186-pair argument](https://github.com/eliottcassidy2000/math/commit/97e768a59d7c3913e2535ef50c4ab803306d2e10) gives $a\le\lfloor(r-1)/48\rfloor$. One derivation: for the signed and centered unsigned coefficients $\alpha_i=a_i-b_i$, $\gamma_i=a_i+b_i-2$ of a changed pair, the norm identities are $\sum\alpha_i^2=3136$, $\sum\gamma_i^2=2916$, $\sum\gamma_i=54$. Thus $\sum a_i b_i=r-1$, and each overlap of type $(8,6)$ spends 48. A given new pair has at most one distinguished eight block in $P$.

For each proposed $r$, enumerate the local count $L$ of seven-contact sites, the eight-contact count $e$, and the nine-contact count $h$. They satisfy $L+e+h=56$ and $e+2h=2r-338$. Use the 197 proof's pair and remainder demands with the new block test; let $L_{\max}(r)$ be the maximum surviving $L$. Globally there are $7n_7$ incidences between seven-contact sites and changed endpoint packings, so $7n_7\le2rL_{\max}(r)$. The exact integer scan then uses only the [original exterior incidence and zero-set moments](https://github.com/eliottcassidy2000/math/commit/cd059ef65092330cc82965f4c91aed28a82bbb5e). For example $r=210$ permits at most four seven-contact sites per endpoint by the local test, too few for any global profile. All $r$ from 197 through 210 fail. The three remaining moment profiles at 211 are not claimed realizable.

The [seven-contact overlap abundance](https://github.com/eliottcassidy2000/math/commit/3c0f1c029917180787b1f4d3c4aed8ae266c44b2) suggested charging at the opposite endpoint; the new step is to use convex pair cost on every site of one distinguished block before summing over the whole exterior. The independent 84-edge reciprocal-cover tests concern a different problem.

```js
function replay(){
const C=n=>n*(n-1)/2;
const F=(m,k)=>k?k*C(Math.floor(m/k))+(m%k)*Math.floor(m/k):m?Infinity:0;
function squares(n,m){if(!n)return m?Infinity:0;let q=Math.floor(m/n);return n*q*q+(m-n*q)*(2*q+1);}
function cells(a,L,u,b){
 function go(k,l,ns){
  if(k===a){if(l!==L)return false;ns.sort((a,b)=>b-a);let t=0;return ns.every((x,j)=>(t+=x)-C(j+1)<=u);}
  for(let q=0;q<=3&&l+q<=L;q++){let z=336-96*q-30*a-2*Math.max(0,b-6*q);if(z<0)continue;let n=Math.max(0,8-q-Math.floor(z/42));if(go(k+1,l+q,ns.concat(n)))return true;}
  return false;
 }
 return go(0,0,[]);
}
function maxL(r){
 let mx=-1;
 for(let h=0;h<=56;h++){
  let e=2*r-338-2*h,L=56-e-h;if(e<0||L<0)continue;
  for(let a=0;6*a<=h&&a<=Math.floor((r-1)/48);a++){
   if(L>3*a)continue;
   for(let b=0;43*a+36*b<=1540;b++){
    let R=1540-43*a-36*b;
    if(F(L,a)+F(6*L,b)>C(L)||2*R<12*a+7*Math.max(0,e-(8*a-L)))continue;
    if(cells(a,L,h-6*a,b))mx=Math.max(mx,L);
   }
  }
 }
 return mx;
}
function global(r,mx){
 let out=[];
 for(let n9=0;n9<=2800;n9++){
  let c=225-r,n8=(4*r*(r-169)-18*n9)/8,n7=(112*r-8*n8-9*n9)/7,z=2800-n7-n8-n9;
  if(![n7,n8,n9,z].every(x=>Number.isInteger(x)&&x>=0)||7*n7>2*r*mx)continue;
  if(9*z<2*c*Math.ceil((392-2*r)/7))continue;
  if(squares(2800,48*z)>56*z+z*z-squares(2*c,9*z))continue;
  out.push([z,n7,n8,n9]);
 }
 return out;
}
for(let r=197;r<=210;r++)if(global(r,maxL(r)).length)throw Error(r);
const boundary=global(211,maxL(211));if(boundary.length!==3)throw Error("boundary");
return {maxL:Array.from({length:15},(_,j)=>maxL(197+j)),boundary};
}
console.log(replay());
```
