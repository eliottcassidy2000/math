# The triangular clock metric is one convex variable per port arc

The [sharp overhead result](https://github.com/eliottcassidy2000/math/blob/b547caaac8a2e9ec3189b0e6f244faf2d3f8b712/research/erdos-triangular-clock-exact-phase-metric-overhead.md) bounds the distance at each phase and leaves the period-three ball census open. Here is an **exact distance formula** in all phases. It requires at most fifteen proper height intervals plus the full bank, with one parity-constrained convex variable per bank, and no enumeration of words or states out to the target distance. The ball-membership inequalities can then be made linear on coordinate residue classes modulo 24; this is a route to the ball count, not a proof of its conjectured period three.

## The antipodal split

At height j mod 6 an a-letter contributes a signed copy of (((-1)^j,ζ^j)). For j=0,1,2 pair the two heights j and j+3. Their triangular directions agree and their dihedral signs are opposite. Let t_j be the sum of their signed counts and s_j the first count minus the second. Then
```
 (t₀,t₁,t₂)=(x+q,z+q,q),       d=s₀−s₁+s₂.
```
A pair with no available height forces t_j=s_j=0; with just one height, s_j is ±t_j as appropriate. When both heights are available, s_j can be any integer of parity t_j and the cheapest count at its two sites is max(|t_j|,|s_j|). In particular let D₀ be the fixed contribution to d from the one-height pairs, and F the sum of |t_j| over the two-height pairs. If there is any flexible pair, the exact least translation-letter cost at q is
```
 max( sum_j |t_j|,  sum_fixed |t_j| + |d−D₀| ).
```
Require q≡d−x−z mod 2 and the absent-pair equalities. Indeed, the free sign counts cover every matching parity between −F and F at no extra cost; beyond an endpoint, one flexible count can extend for exactly the excess. With no flexible pair, instead require d=D₀ and use sum |t_j|. The maximal support is a constraint on where letters are inserted, not a mandate to use all visited sites.

## Buy only the necessary walk

The lifted b-walk visits an interval [l,r] containing 0 and exits at j≡k mod 6. The minimum cost to visit both endpoints and then exit at j is 2(r−l)−|j|, by comparing the two orders of visiting the endpoints. If r−l≤4 these are precisely the fifteen proper intervals used by the formula. If all six residues are visited, the sharp walk costs for k=0,…,5 are (6,5,6,7,6,5): five steps visiting six residues must be monotone, and six steps must end at even phase. The bounds are attained by intervals or, for k=0, one full circuit. Other walks visiting all six do not give extra translation choices. Minimize walk cost plus translation cost over these banks.

Without equalities fixing q, the translation cost is the maximum of at most sixteen affine functions of q. It is coercive and convex; evaluating the two nearest integers of the correct parity at each intersection of distinct-slope lines suffices. For ball membership one can instead require every linear expression ≤R−walk and eliminate q=2u+ρ by comparing the integral bounds on u. The original q slopes have absolute values at most four: the first sum has three unit slopes, and the other term has at most two fixed slopes plus the absolute value of their signed sum. Thus the nonzero coefficients of u are among 2,4,6,8 in absolute value. Fixing coordinate residues modulo 24 removes all rounding in this elimination, also in the equality cases. The resulting union of polyhedra is a finite *exact* counting problem; its vertex denominators and cancellations still need analysis before claiming the observed period three.

The same split works for the reduced odd-cycle module ℤ[X]/(1+X+⋯+X^(ℓ−1)) with odd ℓ, studied in [the odd-clock atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/8df31cc7d80e164e8c5166a9eba0b43a4c625c78/abstract-concepts/gilbreath-two-short-gap-persistence-and-odd-clock-volume.md): pair j with j+ℓ, use t_j=x_j+q with the last x_j=0, and compare residues modulo 2ℓ. A full coverage walk costs 2ℓ at phase 0 and 2ℓ−2+min(k,2ℓ−k) at nonzero phase. Indeed a width-(2ℓ−1) interval attains the latter, and a larger interval either has the same maximal absolute exit or width at least 2ℓ+min(k,2ℓ−k). This does not use root-of-unity linear relations peculiar to a composite cyclotomic quotient.

The [marked joint seam](https://github.com/eliottcassidy2000/math/blob/000e8bb2433d2967783c72d94ce4a408ac067ae4/research/weil-triangular-local-model-exact-mixed-seam-and-order.md) motivates retaining both translations, [the marked gluing atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) motivates retaining the visited interval rather than just its phase, and the [Gilbreath full CRT bank](https://github.com/eliottcassidy2000/math/blob/5a0de6b97d4fd2e031f6a9bb24bce8b57d2a5ba1/research/weil-gilbreath-nineteen-sites-full-crt-68-bit-optimum.md) offers the same contrast between separate readouts and a joint receipt.

## Exact implementation

The formula agreed with an independent Cayley BFS on all states through radius 12 and every 23rd enumerated state past that through radius 27: 36,918 comparisons.
```js
const metric=function metric(d,x,z,k){
const mod=(a,m)=>(a%m+m)%m, C=[x,z,0],rho=mod(d-x-z,2);
let best=Infinity;
function test(mask,walk){
 let fixed=[],both=[],None=[];
 for(let j=0;j<3;j++){
  const a=!!(mask&(1<<j)),b=!!(mask&(1<<(j+3)));
  if(a&&b)both.push(j);else if(a||b)fixed.push([j,(a?1:-1)*((-1)**j)]);else None.push(j);
 }
 const A=fixed.reduce((v,[j,s])=>v+s*C[j],0),B=fixed.reduce((v,[,s])=>v+s,0);
 let q0=null;
 for(const j of None){if(q0!==null&&q0!==-C[j])return;q0=-C[j];}
 if(!both.length){
  if(B){if((d-A)%B)return;const q=(d-A)/B;if(q0!==null&&q!==q0)return;q0=q;}
  else if(d!==A)return;
 }
 function evaluate(q){
  if(mod(q,2)!==rho)return;
  const t=C.map(a=>a+q), total=t.reduce((v,w)=>v+Math.abs(w),0), avail=both.reduce((v,j)=>v+Math.abs(t[j]),0);
  best=Math.min(best,walk+total+(both.length?Math.max(0,Math.abs(d-A-B*q)-avail):0));
 }
 if(q0!==null){evaluate(q0);return;}
 function forms(L){let F=[[0,0]];for(const [s,v] of L)F=F.flatMap(([a,b])=>[[a+s,b+v],[a-s,b-v]]);return F;}
 const F=forms(C.map(c=>[1,c]));
 if(both.length)F.push(...forms([...fixed.map(([j])=>[1,C[j]]),[-B,d-A]]));
 evaluate(rho);
 for(let i=0;i<F.length;i++)for(let j=0;j<i;j++)if(F[i][0]!==F[j][0]){
  const q=(F[i][1]-F[j][1])/(F[j][0]-F[i][0]),n=2*Math.floor((q-rho)/2)+rho;
  evaluate(n);evaluate(n+2);
 }
}
test(63,[6,5,6,7,6,5][k]);
for(let w=0;w<=4;w++)for(let l=-w;l<=0;l++){
 let mask=0;for(let h=l;h<=l+w;h++)mask|=1<<mod(h,6);
 for(let t=l;t<=l+w;t++)if(mod(t,6)===k)test(mask,2*w-Math.abs(t));
}
return best;
};
```
