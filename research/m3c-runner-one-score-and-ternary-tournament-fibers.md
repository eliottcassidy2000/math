# The old M3c score and the ternary simplex: a sharp tournament repair

The [original runner M3c archive](https://github.com/eliottcassidy2000/math/blob/2712a940827563dd47bc89163314ed91d571d53f/04-computation/lrc14_tourmap_character-spectral_kps-S2-wf.py) computes a Rademacher score difference, not a rank-three Max-Cut objective. [The later score-frieze decomposition](https://github.com/eliottcassidy2000/math/blob/a6d713ced06c0bacf535a273cf9a5d1407f32858/research/m3c-frieze-simplex-score-circulation-volume.md) associates to an arbitrary real tournament margin matrix its canonical centered score, the row divergence divided by n. [The modular weighted result](https://github.com/eliottcassidy2000/math/blob/6db8fc4fa0ed9e3cb36adf1712f0da315bca4b32/research/m3c-integral-score-circulation-critical-group-and-modular-blindness.md) exhibits an entire kernel over residue rings. Restrict the margins to actual tournament signs and combine the canonical score with [the marked ternary triangle frieze](https://github.com/eliottcassidy2000/math/blob/579b11bae1bb05669667e00e17db6bdc529687f0/research/mondrian-simplex-ternary-frieze-and-oriented-mc3.md). The exponentially many weighted charts shrink to a very small list.

## Exact scores, or one mark when possible

For a labelled tournament T let d_i be outdegree, so row divergence is 2d_i−(n−1). The ternary face chart reads a_ij+a_jk+a_ki in F₃ for every labelled triangle. Its known fiber is: all cyclic rotations of the ordered strong components in the nonstrong case; one or two tournaments in the strong case, the only two-element case being reversal of the quotient on three nonempty cyclic blocks.

* In a nonstrong fiber, **the exact outdegree of any named vertex** distinguishes the entire fiber. Inside its own strong component the outdegree is constant. As the components are cyclically rotated, its contribution from components after its own component ranges over the strictly increasing partial sums of positive component sizes in the cyclic order following it. One exact score therefore recovers all n(n−1)/2 orientations from the face chart.
* In a strong two-element fiber with block sizes t_0,t_1,t_2, the difference in outdegree at every vertex of block i is t_(i−1)−t_(i+1), with a consistent choice of direction of comparison. Therefore the full exact score vector identifies the element unless **all three blocks have equal size**. In an unequal instance, one suitably chosen score suffices; in an equal instance no score helps, and one named interblock arc is necessary and sufficient.

In particular the face chart plus exact scores is injective whenever n is not divisible by 3. This is not a statement about the scores on the historical runner input itself; that specific score produces a gradient. It concerns the runner-style canonical score read of an arbitrary tournament.

## Modular scores

If the outdegrees, rather than the real normalized scores, are read mod N≥2, a nontrivial rotation across a prefix of s vertices remains invisible to the entire score vector exactly when N divides both n and s. Indeed the changes are n−s on one shore and −s on the other, up to a global sign. A strong two-element fiber remains invisible exactly when its three block sizes are equal modulo N. If one reads divergences mod N instead, replace N in these tests by N/gcd(N,2). In particular both descriptions agree for N=3 when combining with the ternary face chart. The n=4, N=3 sign-tournament chart with all face and score reads is injective, although the ambient weighted behavior in other sizes and moduli need not be.

This is a scoped negative test for any proposed Mondrian seam using only face returns and aggregate score: equal-size cyclic blocks remain aliased even when exact scores are transmitted. One genuinely oriented interblock wire would repair that seam; its geometry is not supplied here.

## Replay

This checks the necessary obstructions and the one-score distinction for fibers of size greater than two against 33,866 labelled tournaments through n=6. The proof above also covers size-two nonstrong fibers and characterizes precisely which strong fibers have equal scores.

```js
let total=0;
for(let n=2;n<=6;n++){
 const E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);
 const groups=new Map();
 for(let z=0;z<2**E.length;z++){
  let A=Array.from({length:n},()=>Array(n).fill(0)),d=Array(n).fill(0);
  E.forEach(([i,j],k)=>{let s=((z>>k)&1)?1:-1;A[i][j]=s;A[j][i]=-s;d[s===1?i:j]++});
  let c='';for(let i=1;i<n;i++)for(let j=i+1;j<n;j++)c+=(A[0][i]+A[i][j]+A[j][0]+3)%3;
  if(!groups.has(c))groups.set(c,[]);groups.get(c).push(d);total++;
 }
 for(const F of groups.values())for(let i=0;i<F.length;i++)for(let j=i+1;j<F.length;j++){
   const a=F[i],b=F[j]; const diff=a.map((x,k)=>x-b[k]);
   if(diff.every(x=>x===0) && (n%3!==0 || F.length!==2))throw Error('unexpected exact tie');
   if(F.length>2&&diff.some(x=>x===0))throw Error('non-unique one score');
   if(F.length>2&&diff.every(x=>x%3===0)&&n%3!==0)throw Error('unexpected modular tie');
 }
}
if(total!==33866)throw Error(total);

```
