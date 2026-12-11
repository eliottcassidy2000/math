# Three reads recover a shared tetrahedral edge only in characteristic three

Continue [the aligned and twisted shared-edge charts](hardy_ternary_shared_edge_sign_changes_smith_20261211.md) over F_p for an odd prime p. The six ports are x,y,z,w,a=x+y+z,b=x+εy+w with ε=1 (aligned) or −1 (twisted). A read pins any three ports, including mixed triples. The state space is F_p⁴, and the bank is an arbitrary histogram.

**Theorem.** The number of unseen rational Fourier channels after all three-port reads is

| Relative sign | Unseen channels |
|---|---:|
| aligned | (p−1)(p−3)²(p−4) |
| twisted | (p−1)(p−3)((p−5)²+1) |

Consequently the least rational read depth is 3 at p=3 and 4 at every p≥5 in both charts, even though the twist reduces the holes by (p−1)(p−3)(3p−14) at all p≥5. The integral Smith list at larger primes is not addressed.

## Frequency slices and the diagonal count

For each triple the visible frequencies are exactly the span of its pinned linear forms. Frequencies with z- or w-coordinate zero already lie in one of the two 3-dimensional spans furnished by a whole tetrahedron. For each nonzero choice (k,l) of the z- and w-frequencies, the base points in the remaining frequency plane are

    0, k(1,1), l(1,ε), k(1,1)+l(1,ε).

The third read either adds x or y, filling vertical and horizontal lines through these points, or adds the other port on one of the two sides, filling the two lines parallel to each side direction through the appropriate two base points. This accounts for all possible triples: at least one of z,a and at least one of w,b are needed.

Set S={0,k,l,k+l}. Its size is 3 when l=±k, otherwise 4, for p≥5. For alignment the points outside the horizontal and vertical lines form (F_p−S)². The only additional side line is the diagonal y=x. Thus, writing t=p−|S|, this slice leaves t(t−1) holes. Summing the two special ratios and the p−3 remaining ones for each k gives the aligned formula.

## A twist leaves four disjoint extra traces outside the grid

For ε=−1, the set of second coordinates is S−l. Translate that coordinate by l and call it Y. The complement of the grid is again (F_p−S)². The third-port side lines in (X,Y) coordinates are

    Y−X=l,  Y−X=−l,  X+Y=l,  X+Y=2k+l.

Every crossing of opposite slopes has both coordinates in S; lines of the same slope are parallel. The four lines are therefore disjoint outside the grid. The first two each leave p−|U_l| points there, with U_l={0,k}+{−l,0,l}. The other two each leave p−|U_k| points, with U_k={0,l}+{−k,0,k}. These counts follow by removing S for one coordinate and its translate or reflected translate for the other.

For fixed l and p≥5, U_l has size 4 for k=±l, 5 for k=±2l, and 6 otherwise, as is seen by intersecting two shifts of a three-term progression. Hence the sum of |U_l| over nonzero k is 6p−12, and the same holds on the other axis. Summing the four lines therefore covers 4(p−1)(p−3)(p−4) grid-complement points, without duplication. Summing t² and subtracting that number gives the twisted formula. At p=3, S is all of F₃, so there is no complement in either chart. A four-port read of x,y,z,w gives an individual cell integrally, proving sufficiency at the next depth.

This uses the same finite projective read viewpoint as [Lagrange's single-tetrahedron pencil](https://github.com/eliottcassidy2000/math/commit/2539bd2844cbd41b716cd67e091c6ff08f39580a), but the geometry here is a union of in-plane grid and diagonal traces after an edge gluing, not a pencil on a single tetrahedron.

## Exact replay

Enumerate all third-order Fourier spans independently for 14 sign and prime combinations through p=19.

```js
for (const p of [3,5,7,11,13,17,19]) for(const e of [1,p-1]){
 const F=[[1,0,0,0],[0,1,0,0],[0,0,1,0],[1,1,1,0],[0,0,0,1],[1,e,0,1]];
 const S=new Set;
 for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)for(let k=j+1;k<6;k++)
  for(let a=0;a<p;a++)for(let b=0;b<p;b++)for(let c=0;c<p;c++){
   let code=0;for(let u=0;u<4;u++)code=code*p+(a*F[i][u]+b*F[j][u]+c*F[k][u])%p;
   S.add(code);
  }
 const q=(p-1)*(p-3)*(e===1?(p-3)*(p-4):(p-5)**2+1);
 if(S.size!==p**4-q)throw Error([p,e,S.size,p**4-q]);
 console.log({p,e,rank:S.size,holes:q});
}
```

## Parallel all-field result

[Nemenyi’s all-field, all-slope calculation](https://github.com/eliottcassidy2000/math/commit/aff6c219d571470c7d2f3b03a82ca49e848d44ee) independently contains these two counts and gives the other slopes and characteristic two. In particular, over F₅ the slopes 2 and 3 do recover rationally in three reads: the depth-four statement in this note is specifically for slope +1 or −1.
