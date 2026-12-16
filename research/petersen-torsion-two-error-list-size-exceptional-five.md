# Two wrong Petersen reports: an exceptional three-way ambiguity at 5

Use the named star code of the [Kneser deletion decoder](https://github.com/eliottcassidy2000/math/blob/1a66224798a77d404a03aa6f2dd6b0f27d4240f3/research/gauss-nine-clock-petersen-torsion-deletion-code.md), based on the critical-group computation of [Ducey–Hill–Sin](https://arxiv.org/abs/1707.09115v3). Its source consists of symmetric edge weights on (p+1) labels with zero row sums, modulo global constants, over `F_p`. A report is one named star modulo constant. The code has distance four, and every distance-four difference is a tetrahedral weighting, with equal weights on opposite edges and the three weights summing to zero.

**Theorem.** The maximum list size within two wrong reports is three at (p=5) and two for every prime (p>5). At 5 there are exactly (60\cdot5^8) received words with three candidates and (900\cdot5^8) with exactly two.

For any two words in such a list, their error supports relative to the received word must be disjoint pairs: otherwise their mutual distance is less than four. Translate one candidate to zero and suppose three candidates have error pairs (A,B,C). Name the other two words (a,b), with error pairs (B,C) respectively. The canonical representatives of (a,b) are supported on (A\cup B,A\cup C), respectively, by the tetrahedral description. Their stars agree modulo constants at both vertices of (A). If there is a spare vertex outside (A\cup B\cup C), its zero coordinate forces both star differences on (A) to be actual zero. All four edges from (A) to (B) in (a) then vanish, and tetrahedral opposite-edge equality and row balance give (a=0), a contradiction. Every nonzero distance-four difference has six midpoints obtained by choosing two of its four coordinates, so a list of size two does occur. At 5 the three disjoint pairs exhaust the labels, so four candidates are impossible.

Write (k) for the constant star difference (a-b) at the first vertex of (A). At that vertex the two edges to (B) in (a) both equal (k), and the two edges to (C) in (b) both equal (-k). Opposite-edge equality gives the same constants at the other vertex of (A). The two internal edges of the pairs in (A\cup B) have weight (-2k) in (a); those of (A\cup C) have weight (2k) in (b). The difference on the internal edge of (A) is (-4k\equiv k\pmod5), exactly the missing coordinate of the common star. Conversely these assignments work for each (k\ne0): take the received word equal to the common report on (A) and zero elsewhere. This is a local characteristic-five resonance. In particular it does not arise merely from the abstract group order, or from losing signs projectively.

**Counting.** For zero in the list, there are 15 choices of (A), three unordered splittings of the other four labels into (B,C), and four nonzero values of (k) after choosing a deterministic order for (B,C). The received word determines its three codewords (by the size bound), and hence these choices. This gives 180 triple centers through zero and (180\cdot 5^8/3) total by translation. The (15(5^2-1)=360) possible weight-four differences each supply six midpoints, giving 2160 incidences through zero. The 180 triple centers each use two incidences, leaving 1800 double centers through zero. Division by two gives the stated global double count.

This uses an actual named-overlap compatibility, not a Smith-list comparison. It complements [the marked Petersen cut pairing](https://github.com/eliottcassidy2000/math/blob/026e603d412ddb095228ace8a8dad2bde47ae7e2/research/petersen-cut-glue-ternary-witt-and-quinary-twist.md): a unit can change the marked arithmetic without changing invariant factors. The Hamming list statement here is about already-computed graph torsion reports, not missing primes, a proof of Gilbreath, or a global shtuka comparison.

## Exact six-label replay

```js
const n=6,p=5,V=[0,1,2,3,4,5],zero="0000";
const mod=x=>(x%p+p)%p;
const choose=(a,k)=>k?[...a.flatMap((x,i)=>choose(a.slice(i+1),k-1).map(y=>[x,...y]))]:[[]];
const report=x=>V.map(i=>{const s=V.filter(j=>j!==i).map(j=>x[i][j]);return s.slice(1).map(v=>mod(v-s[0])).join("");});
const counts=new Map();
for(const [a,b,c,d] of choose(V,4)) for(let s=0;s<p;s++)for(let t=0;t<p;t++){
 if(!(s||t))continue;
 const x=V.map(()=>V.map(()=>0));
 for(const [i,j,w] of [[a,b,s],[c,d,s],[a,c,t],[b,d,t],[a,d,mod(-s-t)],[b,c,mod(-s-t)]])x[i][j]=x[j][i]=w;
 const q=report(x);
 if(q.filter(v=>v!==zero).length!==4)throw Error("weight");
 for(const A of choose([a,b,c,d],2)){
  const key=q.map((v,i)=>A.includes(i)?v:zero).join(":");
  counts.set(key,1+(counts.get(key)??0));
 }
}
const hist={};for(const k of counts.values())hist[k+1]=1+(hist[k+1]??0);
if(hist[2]!==1800||hist[3]!==180||Object.keys(hist).length!==2)throw Error(JSON.stringify(hist));
console.log(hist);
```
