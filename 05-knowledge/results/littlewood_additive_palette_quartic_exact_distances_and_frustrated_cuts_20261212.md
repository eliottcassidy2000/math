# Additive-palette quartet distance: two exceptional small orders

December 12, 2026. Continue [the Smith and balance dictionary](https://github.com/eliottcassidy2000/math/blob/dc0d7080ff9f5162a5a3e40f3bd52f459d3a5740/05-knowledge/results/littlewood_additive_tournament_palette_quartic_smith_and_block_decoding_20261212.md). Orient cycles once and count nonzero additive sums; switching and global common two-torsion are quotiented out. For every nontrivial abelian palette A the full rooted and full unrooted distance are:

| n | All rooted checks | All four-cycle checks |
|---|---:|---:|
| 4, exponent two | 2 | 2 |
| 4, some 2a≠0 | 1 | 1 |
| 5, exponent two | 4 | 6 |
| 5, some 2a≠0 | 4 | 5 |
| n≥6, either | 2(n−3) | (n−2)(n−3) |

For n≥6 the unrooted minimum occurs only for a single nonzero arc change in the quotient. Thus enlarging the palette changes the no-noise sparse construction dramatically, but changes the full minimum distance only in small orders.

## Rooted count

Normalize the root star. At a leaf v, compare the labels of the outgoing edges v→u. Its rooted checks count all pairs of distinct values, because a path u,v,w has leaf sum x_vw−x_vu. A mixed leaf, having at least two values, contributes at least n−3. A pure leaf has a constant value c_v and any two pure leaves have c_u=−c_v. If there are three pure leaves then their constants must coincide and be killed by two. For n≥5, at most one mixed leaf would give at least three pure ones; the potential lone mixed leaf would then have the same value out to all its neighbors, contradiction. So the rooted weight is at least 2(n−3), attained by one changed leaf edge.

At n=4 the checks are a+b,b+c,c+a around the leaf triangle. For a value c with 2c≠0, values (c,−c,c) leave just one nonzero check; in exponent two the sum of the three outputs is 0, so exactly one is impossible and two are attained.

## Unrooted count

For n=5 the root average gives at least five changed cycles, since every changed cycle is counted at its four roots. To attain five, every root must see rooted weight four. At a fixed root that means exactly two mixed leaf stars and two pure ones. In exponent two the two pure constants already coincide, forcing a single exceptional leaf edge and weight six, not five. In the other case choose leaf order u,v,w,z and set the forward labels
```
x_uv=x_uw=x_uz=c,   x_vw=x_vz=−c,   x_wz=c,   2c≠0.
```
It gives four rooted and exactly one unrooted-on-the-leaves nonzero check (the three sums there are 0,−2c,0 up to cycle signs). Thus five is sharp.

For n≥6 adapt the [two-trivial-deletion lemma](https://github.com/eliottcassidy2000/math/commit/7dd7cc0b0df7518f257e7861b15aa5e64bedc4c6). If two vertex deletions are trivial, normalize at a root common to them. The surviving leaf constants lie in A[2]. A common leaf edge makes them agree, so only the edge between the deleted vertices can be exceptional. Otherwise there is at most one trivial deletion. Every changed cycle survives n−4 deletions. At n=6 at least five deletions cost at least five each, so the weight is at least 25/2, strictly higher than the one-edge value 12. Induction then bounds these non-single-edge cases by (n−1)(n−3), strictly above the one-edge value (n−2)(n−3).

## A robust design objective for a selected odd palette bank

If A has odd order and the selected signed observation graph is injective, its minimum distance is exactly
```
min over nonempty S [ |boundary(S)| + fr(S) ],
```
where fr(S) is the minimum number of violated internal gain edges over assignments of signs ±1 to S. The upper bound follows by labeling S with signed copies of one nonzero a and setting all remaining labels to zero. For the lower bound, take any nonzero label vector and choose S to consist of its coordinates in any one nonzero sign-orbit {a,−a}. All boundary comparisons are nonzero and the internal errors are at least fr(S). This replaces ordinary edge connectivity in the odd-palette model. It gives an exact design objective but does not find the optimum sparse robust bank.

The code checks 12 cyclic-palette cases and their three smallest tournament orders.

```js
function verify(){
const out=[];
for(let n=4;n<=6;n++)for(let q=2;q<=(n===6?3:6);q++){
 let idx=Array.from({length:n},()=>Array(n).fill(-1)),m=0;
 for(let i=1;i<n;i++)for(let j=i+1;j<n;j++)idx[i][j]=idx[j][i]=m++;
 const C=[];
 for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)for(let c=b+1;c<n;c++)for(let d=c+1;d<n;d++)
  for(const v of [[a,b,c,d],[a,b,d,c],[a,c,b,d]])
   C.push([a===0,v.flatMap((x,i)=>{const y=v[(i+1)%4],k=idx[x][y];return k<0?[]:[[k,x<y?1:-1]];})]);
 let full=Infinity,root=Infinity;
 for(let j=1;j<q**m;j++){
  let z=j;const w=Array.from({length:m},()=>{let a=z%q;z=Math.floor(z/q);return a});
  let D=0,R=0;
  for(const [on,E] of C)if(E.reduce((a,[k,s])=>a+s*w[k],0)%q){D++;if(on)R++}
  if(D)full=Math.min(D,full);if(R)root=Math.min(R,root);
 }
 const ff=n===4?(q===2?2:1):n===5?(q===2?6:5):(n-2)*(n-3);
 if(full!==ff||root!==(n===4&&q>2?1:2*(n-3)))throw Error([n,q,full,root]);
 out.push([n,q,root,full]);
}
return out;
}
console.log(verify());
```
