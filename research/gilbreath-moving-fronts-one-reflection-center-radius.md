# One center trace determines every period-doubling lift of a moving-front prefix

The [period-512 width-twelve result](https://github.com/eliottcassidy2000/math/blob/ec5263489a9f803d07a023139b2eec418f2be73c/research/gilbreath-twelve-moving-fronts-period512-minimum185.md) uses scalar return maps of periodic prefixes. The earlier exact search finds Fix(F²) by repeatedly running the whole two-period map. A doubling extension can instead be enumerated from **one center trace**, after a binary search on F rather than F². The rule below gives all valid doubling lifts, not a higher-width witness.

Let F be a composition over one forcing period of maps x↦||x−b_i|−c_i| with integral b_i,c_i≥0, and F preserving [0,M]. Work first on the real interval. The function F(x)−x is nonincreasing. Any nontrivial 2-cycle forces F to reflect the interval between its endpoints: 1-Lipschitz continuity and the two endpoint images force equality on that whole interval. Therefore, if any doubling is possible, F has exactly one fixed point c, namely the center of reflection. There cannot be an additional fixed point outside that reflective interval because F(x)−x has strict positive and negative signs at its two endpoints. If the proposed 2-cycle is integral, c lies on the half-integer grid. Test the first zero by binary search on this doubled grid. If there is no zero on the grid, there is no integral doubling lift.

Track this center through all the elementary absolute values. At one update with input y, record the two distances

    |y−b_i|,  ||y−b_i|−c_i|.

Let R be the minimum of all these distances and of c and M−c. For every 0<t<R, the two endpoints c±t straddle the evolving center, encounter no fold, and keep their distance 2t at every substep. The accumulated derivative sign is the product of the signs of y−b_i and |y−b_i|−c_i along the center trace. If R>0 and this product is negative, F reflects the entire closed interval [c−R,c+R] by continuity. If the sign is positive, none of its off-center points are 2-periodic.

Conversely a pair exchanged by F cannot have its distance shrink anywhere along the one-period trace, since later substeps cannot enlarge it. Until a first fold the pair is symmetric about the center trajectory. If its radius exceeds any recorded distance, it straddles the corresponding fold strictly, shrinking its distance. This is impossible. Equality at the recorded distance is allowed, and a center on a fold rules out all positive radii. Consequently **all** integral doubling lifts are exactly the complementary pairs x,2c−x in [c−R,c+R] with x<c, provided the sign is negative. This exposes the limiting fold rather than just finding that the final return is a reflection.

The following replay takes the two preceding coordinate traces a,b, so c_i=|b_i−a_i|. It returns the pairs in coordinate units after using integer arithmetic on the half-grid. Against direct F² classification it passed 20,000 generated forcing traces (caps up to 100, lengths up to 19). The proof does not assume those forcing traces themselves are legal periodic prefixes.

```js
function mirror(a,b,M){
 const p=a.length, ff=x=>{for(let i=0;i<p;i++)x=Math.abs(Math.abs(x-2*b[i])-2*Math.abs(b[i]-a[i]));return x;};
 let l=0,r=2*M;while(l<r){const z=(l+r)>>1;if(ff(z)>z)l=z+1;else r=z;}
 const c=l;if(ff(c)!==c)return [];
 let y=c,R=Math.min(c,2*M-c),sign=1;
 for(let i=0;i<p;i++){let u=y-2*b[i],v=Math.abs(u)-2*Math.abs(b[i]-a[i]);R=Math.min(R,Math.abs(u),Math.abs(v));sign*=Math.sign(u)*Math.sign(v);y=Math.abs(v);}
 if(sign!==-1||!R)return [];
 const out=[];for(let z=c-R+(c-R)%2;z<c;z+=2)out.push([z/2,c-z/2]);return out;
}
```

The all-length theorem is for the synthetic moving-front model; it neither verifies a period-1024 witness at width thirteen nor estimates the height of prime-derived lanes.
