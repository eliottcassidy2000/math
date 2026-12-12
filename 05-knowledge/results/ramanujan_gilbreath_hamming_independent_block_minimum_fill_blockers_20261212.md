# Sharp blockers for every independent Hamming-block tiling

[Lagrange's local blocker census](https://github.com/eliottcassidy2000/math/commit/b140e58c188011506e31914a909023327ab07602) says a hard nonagon needs four deleted triangles to kill all minimum fills. The only four-deletions close all directions at one of its nine flags. Requiring that every flag keep an in-chart direction raises the local minimum to six, attained by 1,944 blockers.

Apply this to the [independent projective-line model](https://github.com/eliottcassidy2000/math/commit/6ecf88bb1d8ea55c5cec32331444fc58c5c73fd2). Write k≥2 for the number of independent blocks and q=9. The minimum fills of C^k are the axis-line tilings of [q]^k, with independent hard nonagon fills on each tile. This section uses **all** minima in the shortened independent model, even for k≥4 where the complete list of tilings is unknown.

| Port condition after deletions | Minimum deleted triangles | Number of sharp blockers |
|:---|---:|---:|
| None | 4k | 9^(2k) |
| Each boundary flag keeps at least one of the 4k directions | 4k | 9^k(9^k−1) |
| Each flag keeps at least one of the four directions in **each** block | 6k | 9^k · 1944^k |

In the last row, 9^k·576^k sharp blockers use only triangles through boundary flags.

## Proof

Every triangle appearing in an old minimum is assigned to the unique potential tile of its axis block and its frozen coordinates. A tile is dead if none of its 108 minimum nonagon fills survive. A tiling survives exactly when all its tiles are live: every local choice can be made independently. In particular, only dead tiles matter in the decision to block all old minima.

The pure tiling in each direction needs at least one dead tile; hence there are at least k. A star of k dead tiles through one boundary word blocks every tiling, since the tile covering that word must be one of the star. Conversely, suppose exactly k dead tiles block all tilings, so there is exactly one per direction. For any pair i,j, tile only in these directions, choosing a uniform i- or j-tiling independently in each plane obtained by freezing the other coordinates. If the two dead lines lie in different planes, avoid each by choosing its opposite direction there. Thus the two dead lines must lie in the same plane, in which case they intersect. Pairwise intersecting axis lines in distinct directions are concurrent: for each coordinate, their fixed values agree among all lines not varying that coordinate. Accordingly the only minimum tile blockers are stars, with q^k choices of center.

The unrestricted optimal triangle count is 4k, achieved by choosing a four-blocker independently on every tile of such a star. These choices give q^k possible closure flags in total for any fixed star (q choices per tile). Other than the star center, a word meets at most one blocked tile, so it always keeps every direction of some other block. The center loses every global direction exactly when all k local closure flags equal it. Removing that one tuple of choices gives the second row, and in particular entails no extra budget. Under the blockwise condition, instead apply Lagrange's six-budget theorem independently on each dead tile. Equality needs exactly k dead tiles with six deletions each, hence again a star. Each local blocker satisfies the blockwise condition, and no direction elsewhere is affected.

## Full dead-tile decision in three blocks

In the three-block model the stars are only the smallest blockers. An arbitrary deleted bank kills all old minima **if and only if** for each unordered direction pair {i,j} there is an intersecting dead i-tile and dead j-tile. The obstruction for that palette is one plane where both possible directions are blocked; in the absence of such a plane the directions can be chosen independently. Every three-block tiling uses at most two directions, which makes the pair test sufficient in this case. In four or more blocks the argument only gives a necessary pair test.

For fixed k, if each triangle is independently removed with probability p tending to zero, the chance of blocking every old minimum is 9^(2k)p^(4k)+O_k(p^(4k+1)). The leading coefficient is the exact count of smallest blockers; distinct smallest blockers overlap only at higher order. Requiring in addition that no flag be completely closed replaces the coefficient by 9^k(9^k−1).

These statements do not say whether a larger fill survives. They also do not apply to [intersecting projective lines](https://github.com/eliottcassidy2000/math/commit/015717acd4e9e0ff22438953039abbec6987129b), where an auxiliary pair can split across two tiles and the dead-tile reduction breaks.

## Replay

Checks every triple of one dead line per direction on q=2,3,9, and directly checks the two-direction tilings for q=2,3. The all-k argument is above.

```js
for(const q of [2,3,9]){
 const pairs=Array.from({length:q*q},(_,i)=>[Math.floor(i/q), i%q]);let stars=0;
 for(const A of pairs)for(const B of pairs)for(const C of pairs){
   // A=(y,z), B=(x,z), C=(x,y), with one killed tile of each color.
   const hit=A[1]===B[1]&&A[0]===C[1]&&B[0]===C[0];
   if(hit)stars++;
   if(q<=3){
     const dead=[A,B,C];let direct=true;
     for(let i=0;i<3;i++)for(let j=i+1;j<3;j++){
       const t=3-i-j,s=(a)=>dead[a][t-(a<t)];
       for(let m=0;m<1<<q;m++)
         if((m>>s(i)&1)===1&&(m>>s(j)&1)===0)direct=false;
     }
     if(hit!==direct)throw Error("tiling mismatch");
   }
 }
 if(stars!==q**3)throw Error("star count");
}

```
