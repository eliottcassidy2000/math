# When the fourth escape moment sees the golden cross-ratio

The [three-direction calculation and variance](https://github.com/eliottcassidy2000/math/blob/de57d6d5491bb4e16332bbf692a830bbc5005a6c/research/grassmann_full_plane_arc_third_escape_census_and_low_shell_separation_20261214.md) forget the direction configuration up to the second moment. For four distinct marked lines the third and fourth moments can be separated *within a single field*: harmonic quartets affect the third, and golden quartets can agree through three moments and split at the fourth. This is a refinement of the atlas's [projective collar and marked-observer distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/weil-foundations.md).

Take a concurrent pencil over F_q and replace four of its members by independently uniform nonzero offsets on those directions. Let C be the correction to q·4−16 in the escape count, and N=q−1. Normalize the four forms to x, y, x+y, x+λy, with λ≠0,1, and normalize the first offset to 1 by scaling the plane. Let H(z) count the N³ possible normalized offset triples by C. In odd characteristic call the cross-ratio harmonic when λ∈{−1,2,1/2}, golden when (λ²−λ−1)(λ²+λ−1)(λ²−3λ+1)=0. Those sets are disjoint except in characteristic 5; harmonic collapses to one value in characteristic 3 (where it is not golden).


| case | [z^0] | [z^1] | [z^2] | [z^3] | [z^4] |
|---|---|---|---|---|---|
| generic, odd char | N³−12N²+56N−104 | 12N²−108N+288 | 52N−264 | 80 | 0 |
| harmonic, odd char ≠3,5 | N³−12N²+52N−80 | 12N²−96N+200 | 40N−144 | 4N+8 | 16 |
| golden, odd char ≠5 | generic +2 | generic −8 | generic +12 | generic −8 | generic +2 |
| char 3, λ=−1 | N³−12N²+44N−48 | 12N²−72N+96 | 16N−32 | 12N−24 | 0 |
| char 5, harmonic = golden | N³−12N²+52N−78 | 12N²−96N+192 | 40N−132 | 4N | 18 |
| char 2, λ²+λ+1 ≠0 | N³−12N²+52N−80 | 12N²−96N+204 | 40N−156 | 4N+20 | 12 |
| char 2, λ²+λ+1 =0 | N³−12N²+52N−74 | 12N²−96N+180 | 40N−120 | 4N−4 | 18 |

For example at q=19, λ=3 gives (2848,2232,672,80,0), λ=4 gives (2850,2224,684,72,2). Exactly 2 normalized charts on the golden quartet have C=4, while none do on the generic quartet. More strongly, H_golden−H_generic=2(z−1)^4 in odd characteristic away from the overlap. The two expectations of (C)_4 differ by 48/N³, with all lower moments identical. In characteristic 2 the last two rows differ by 6(z−1)^4. For odd characteristic other than 3,5 the harmonic minus generic third factorial moment, before dividing by N³, is 24(N−2).

## Exact finite proof

For each ray j, the other three lines hit it once, at coordinates b_i/D_ij, where D_ij is form i applied to the direction vector (−v_j,u_j) of ray j. Their local correction is 3 minus the number of distinct hit coordinates. Write E_ik for equality of two hits on that ray and E_all for triple equality. The ray weight is exactly

    1 + (z−1) Σ_{i<k} E_ik + (z²−3z+2) E_all.

This follows on the three partitions into distinct, pair, or triple: it gives 1,z,z². Multiply the four ray weights before averaging. There are 5⁴ choices of local terms, and each chosen mark becomes a proportionality b_k=(D_kj/D_ij)b_i. Triple equality uses two independent comparisons. Draw these as edges among the four offsets. A selection is feasible exactly if the product around every cycle is one. For c components the choice has N^(c−1) normalized solutions (one scale is fixed), including isolated vertices. This is the standard balanced-cycle rule for [gain graphs](https://www.sciencedirect.com/science/article/pii/0095895689900634) applied to the marked-ray weights.

For reproducibility the code below evaluates the whole table; it uses an abstract field interface and returns the coefficient of N^j z^i at H[i][j]. To check that the cases are exhaustive, enumerate simple cycles in the four-vertex multigraph using both ray labels available to any edge. Up to inversion their products have the following distinct values as rational functions (the two same-ray edges for a triple are already among these labels):
 
    −1, −(λ−1), −λ/(λ−1), −λ, −λ²/(λ−1),
     1,  λ−1,    λ/(λ−1),   λ/(λ−1)², λ, λ(λ−1).

Setting these equal to 1 yields precisely the named cases, including the characteristic-2 changes. Within each generic class the balanced cycles are unchanged; the three harmonic values, and the possible golden values, are respectively permuted by relabeling the normalized quartet (the six cross-ratio transforms). Thus one representative suffices for each polynomial row. This is a census of the offset model and, when q>8, of the correction conditional on the four directions in the distance-four shell.


```js
function pol(Q, mul,inv, neg, l, lm1) {
 const D=[[null,[1,0,0],[1,0,0],[1,1,0]],[[-1,0,0],null,[-1,0,0],[-1,0,0]],[[-1,0,0],[1,0,0],null,[1,0,1]],[[-1,1,0],[1,0,0],[-1,0,1],null]];
 const pw=(a,k)=>k===0?1:k<0?pw(inv(a),-k):mul(a,pw(a,k-1));
 const div=(a,b)=>mul(a,inv(b));
 const d=(i,j)=>{let [s,a,b]=D[i][j];let v=mul(pw(l,a),pw(lm1,b));return s===1?v:neg(v)};
 const c=(a,b)=>a.reduce((v,x,i)=>(b.forEach((y,j)=>v[i+j]+=x*y),v),Array(a.length+b.length-1).fill(0));
 const H=Array.from({length:9},()=>[0,0,0,0]);
 function rec(j,E,P){if(j<4){let v=[0,1,2,3].filter(i=>i!==j),e=(a,b)=>[v[a],v[b],div(d(v[b],j),d(v[a],j))];rec(j+1,E,P);for(let [a,b] of [[0,1],[0,2],[1,2]])rec(j+1,[...E,e(a,b)],c(P,[-1,1]));rec(j+1,[...E,e(0,1),e(0,2)],c(P,[2,-3,1]));return}
 let z=[0,0,0,0],k=0;for(let i=0;i<4;i++)if(!z[i]){z[i]=1;k++;let st=[i];while(st.length){let u=st.pop();for(let [a,b,g] of E){if(u===b)[a,b,g]=[b,a,inv(g)];if(u!==a)continue;let n=mul(z[u],g);if(z[b]&&z[b]!==n)return;if(!z[b]){z[b]=n;st.push(b)}}}}
 P.forEach((x,i)=>H[i][k-1]+=x)}
 rec(0,[],[1]);return H;
}
function prime(p,l){const m=(a,b)=>a*b%p;const iv=a=>{let w=1;for(let j=0;j<p-2;j++)w=m(w,a);return w};return pol(p-1,m,iv,a=>p-a,l,l-1);}

```
