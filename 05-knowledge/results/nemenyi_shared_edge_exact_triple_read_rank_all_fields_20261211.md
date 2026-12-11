# Exact triple-read rank for the shared tetrahedral edge

[Hardy’s shared-edge computation](https://github.com/eliottcassidy2000/math/blob/d9059e09657b95002b00ac3c7e1ac0278ebee5ce/05-knowledge/results/hardy_ternary_shared_edge_sign_changes_smith_20261211.md) gives two-read ranks over odd primes and the full three-read result over F₃. The three-read rank can be counted exactly over every finite field. Use six named ports x,y,z,w,a,b on an arbitrary histogram over F_q⁴, where

    a=x+y+z,   b=x+βy+w,   β≠0.

Put M = q⁴ minus the rational rank of the read matrix when any three named ports can be pinned. Then M=(q−1)D, with

| Case | D |
|---|---:|
| Odd characteristic, β=1 | (q−3)²(q−4) |
| Odd characteristic, β≠1 | (q−5)(q−4)² + 2·1_{β=−1} |
| Characteristic 2, β=1 | (q−2)(q²−8q+17) |
| Characteristic 2, β≠1 | (q−5)(q−4)² |

Thus at q=5 the slopes 2 and 3 recover the whole bank over Q in three reads, while the aligned slope misses 16 channels and the sign-reversed slope misses 8. At q=4 the twist recovers the bank but alignment misses 6. For every odd q≥7 and every slope, four reads are necessary and sufficient. “Recover” here is rational identifiability, not integral saturation.

## Reduce the read to a plane of shared frequencies

The row space for a choice of ports is spanned in the additive Fourier basis by their frequency span over F_q. Use a nontrivial additive character on the field and the induced nondegenerate pairing; complexification does not change rational rank. Frequencies with either private coefficient zero are read by the three coordinates in the other tetrahedron.

For nonzero private coefficients k and l, normalize the shared coordinates by k and put t=l/k. Write A=(1,1), B=(1,β). One port from each private pair {z,a} and {w,b} gives one of the four shared corners 0,A,tB,A+tB. The third port is either x or y, making the grid of lines at

    X={0,1,t,1+t},   Y={0,1,βt,1+βt},

or it is the other member of one private pair. Using both members of a private pair makes parallel lines through two of the corners, in direction A or B respectively. This lists all reads with both private frequencies nonzero.

If aligned, the four extra lines reduce to the diagonal; both sets X and Y are X. The unread count at t is (q−|X|)(q−|X|−1). In odd characteristic |X|=3 at t=±1 and 4 at all other t. In characteristic two it is 2 at t=1 and 4 elsewhere. Summing gives the aligned rows of the table.

## Exact cancellation of the four diagonal lines

If β≠1, the two A-parallel lines and two B-parallel lines meet each other only at the four grid corners, which are already read. Thus their contributions outside the grid add without overlap. For the line through zero of slope one, the points eliminated by the grid have x-coordinates

    X∪Y = {0,t,βt}+{0,1}.

This union has size six minus the number of directed differences equal to 1 in the three-point set {0,t,βt}. Across t≠0, each of the six directed differences of {0,1,β} equals 1 after scaling by exactly one t. The summed off-grid contribution of this line over t is therefore (q−1)(q−6)+6. Central reflection around half the sum of the two corner increments, written as (x,y)↦(1+t−x,1+βt−y) so it also works in characteristic two, gives the same result for the parallel line. For slope β the grid excludes

    X∪β⁻¹Y = {0,1,β⁻¹}+{0,t},

on the line through zero. Again, each of the six directed differences contributes at precisely one t. The fourth line follows by the same reflection. Hence subtract 4[(q−1)(q−6)+6] from the grid complement summed over t.

In odd characteristic the summed grid complement is (q−1)(q−4)²+4(q−4)+2·1_{β=−1}. The correction 2 comes precisely from when the x and y collapses occur at the same t. In characteristic two the two individual collapsed grid widths drop by two each, so the linear correction remains 4(q−4), but they occur at different t because β≠1. Simplifying gives the twisted rows. Finally multiply by q−1 choices of k. The proof is a direct finite-field arrangement count, in the spirit of [Athanasiadis’s finite-field method](https://www.sciencedirect.com/science/article/pii/S0001870896900596), and includes the small fields explicitly without assuming generic coefficients.

## Replay

Enumerate the frequency spans of every triple of the six forms, independently of the plane calculation. This verifies 90 prime/ratio cases through 23. The counting proof above also covers nonprime fields.

```js
function rank(p,b){
 const V=[[1,0,0,0],[0,1,0,0],[0,0,1,0],[0,0,0,1],[1,1,1,0],[1,b,0,1]];
 const seen=new Uint8Array(p**4);
 for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)for(let k=j+1;k<6;k++)
  for(let s=0;s<p;s++)for(let t=0;t<p;t++)for(let u=0;u<p;u++){
   let a=0;for(let ell=3;ell>=0;ell--)
    a=a*p+(s*V[i][ell]+t*V[j][ell]+u*V[k][ell])%p;
   seen[a]=1;
  }
 return seen.reduce((a,v)=>a+v,0);
}
let cases=0;
for(const p of [3,5,7,11,13,17,19,23])for(let b=1;b<p;b++){
 const gap=b===1?(p-3)**2*(p-4):(p-5)*(p-4)**2+2*(b===p-1);
 if(rank(p,b)!==p**4-(p-1)*gap)throw Error([p,b]);
 cases++;
}
console.log(cases); // 90
```

Archive draws: the [fixed-moment Newton circuit](https://github.com/eliottcassidy2000/math/commit/a1f02fa5ef50a3a1eec596a4136da75bc999d198) suggests retaining a single exceptional signed direction; the [colored-diamond audit](https://github.com/eliottcassidy2000/math/commit/d427ba7d9f2b2da948ed2b684ba87ef9fd1806b5) separates the lattice from chosen directions; and the [bilinear one-apex bound](https://github.com/eliottcassidy2000/math/commit/a2de7874e0292ff1e0dcfebdd5a785df49f2dbc2) motivates treating the exceptional alignments explicitly instead of dropping them from the bulk count.
