# Modulus four: the optimal fractional rate is attained exactly at distance multiples of 24

In the [four-mask fixed-bank spectrum](https://github.com/eliottcassidy2000/math/blob/942a70ceb99311dba69fb810c119c4c1abb5841f/research/heraclitus-gilbreath-four-mask-fixed-modulus-all-distance-spectrum.md), modulus four has sharp fractional length 7D/4, but saturation of that bound is a separate integral question. **A bank of length exactly 7D/4 and minimum distance at least D exists iff 24 divides D.** Its report partitions at equality have uniquely determined multiplicities (allowing relabeling of output symbols and reordering of reads): each singleton appears D/24 times, each two-bit clipped count D/6 times, each three-bit XOR D/8 times, and the four-bit XOR D/12 times. This shortens the known 84-row, distance-48 block to the primitive 42-row, distance-24 block.

## Symmetric proof

There are just two essential row types on any guarded subset: use all factors 2 (read subset count clipped at two), or all factors 3 (read XOR). These are simultaneously available at addresses 13 and 14 respectively. Factors equal to 1 are ignored. All other informative partitions are OR rows from zero factors, which are dominated by the clipped count on the same subset. Singletons of either type are identical up to names of their outputs. In fact a nontrivial OR row on a subset of size ≥2 strictly loses averaged witness capacity below, except possibly if the clipped row itself is not tight; to see strictness for size 2 or 3, take adjacent masks of sizes 2 and 3 (pair orbit 232) with one and two hits in the subset. Size 4 clipped rows already lose capacity. Thus the equality classification is a classification of the original partitions as well.

Classify unordered pairs of input masks by the smaller and larger Hamming weights and their intersection size. Give per-pair weights 4,2,4,2 to the four classes 110,120,220,232 respectively, and zero to the rest. Their total weight is 84 since the classes contain 6,12,3,12 pairs. A row separates at most 48 of this weight. The capacity by support size 1,2,3,4 is respectively 48,48,48,24 for clipped counts and 48,40,48,48 for XOR. Thus if the bound is saturated every bank row must be tight and every positive-weight pair has distance exactly D.

Write S,B,C,E,F for the totals of singleton, pair clipped, triple clipped, triple XOR, and full XOR rows. Sum distances over the positive-weight classes 110 and 220 to get 3S+4B+3C+3E=6D and 3S+B+3C+3E=3D. Hence B=D and S+C+E=2D/3. The class 332 (two triples with intersection 2) has 3S+4B+3E total separation and needs 6D. Therefore C=0 and every 332 pair is tight too. Length gives F=D/12. The exact 120 separation equation gives 9S+8B+3E+12F=12D, so S=D/6 and E=D/2. The 343 class has total S+2B+3E+4F=4D, so it is also tight.

There are now 15 possible nonzero column types. The matrix of the six tight pair classes on these 15 columns has column rank 15. For transparency the replay below checks it by integer Gaussian elimination over F_101; rank over Q must then be full. The unique solution is symmetric under all four-bit permutations, so divide S,B,E by 4,6,4 respectively. The combined denominators give exactly 24. The same replay checks every pair's distance in the 42-read primitive bank. Concatenation gives every multiple. This does not claim the optimum rounding at intermediate distances.

```js
const pop=n=>n.toString(2).replaceAll('0','').length;
const P=[];for(let i=0;i<16;i++)for(let j=i+1;j<16;j++)P.push([i,j]);
const R=Array.from({length:15},(_,i)=>i+1);
const kind=(a,b)=>[Math.min(pop(a),pop(b)),Math.max(pop(a),pop(b)),pop(a&b)].join('');
const read=(g,m)=>pop(g)<=2?Math.min(2,pop(g&m)):pop(g&m)%2;
const row=(a,b)=>R.map(g=>+(read(g,a)!==read(g,b)));
const M=P.filter(p=>['110','120','220','232','332','343'].includes(kind(...p))).map(p=>row(...p));
const mod=x=>((x%101)+101)%101;
let rank=0;
for(let j=0;j<15;j++){
 const i=M.findIndex((r,i)=>i>=rank&&r[j]);
 if(i<0) continue;
 [M[i],M[rank]]=[M[rank],M[i]];
 const v=M[rank][j];
 const inv=Array.from({length:100},(_,i)=>i+1).find(w=>mod(v*w)===1);
 M[rank]=M[rank].map(x=>mod(x*inv));
 for(let k=rank+1;k<M.length;k++){const c=M[k][j];M[k]=M[k].map((v,i)=>mod(v-c*M[rank][i]));}
 rank++;
}
if(rank!==15)throw Error('rank');
const mult=R.map(g=>[0,1,4,3,2][pop(g)]);
if(mult.reduce((s,a)=>s+a,0)!==42)throw Error('size');
if(Math.min(...P.map(p=>row(...p).reduce((s,b,i)=>s+b*mult[i],0)))!==24)throw Error('distance');
```

A common fractional cost controls the asymptotic slope, not the physical integer period. Here the extra pair classes 332 and 343 appear only after enforcing saturation. They retain the information hidden by the first witness, much as the marked cycle quotient retains an integral seam after scalar lengths are known. This concerns the prepared finite mask, not its occurrence at actual primes.
