# Ternary seam fault distance and the six hidden factorizations

**PROVED** in the labeled binary tournament seam model of [the clean ternary observer](https://github.com/eliottcassidy2000/math/blob/ab1ab08b4e09aa81517de3482eeefd44afab7895/research/tournament_mod3_seams_reconstruct_without_exact_upgrade_20261215.md). This protects ternary seam replies from the start, not exact upgrades after a trusted mod-four report.

For n≥5 the full mod-three seam code has exact minimum distance
```
n=5: 3;     n=6: 9;     n≥7: (n−2)(n−3).
```
For n≥7, distance is attained only by the difference of a single arc (up to its nonzero scalar). On five labels the minimum fixed distinct bank sizes are **10 clean, 11 for one erased reply, and all 15 for one wrong reply**. There are exactly **30** optimal 11-read banks. These are fixed-bank statements; they do not assert an adaptive noisy price.

## Ternary differences and the K6 dual dictionary

The seam on a four-set removes one perfect matching of its induced K4 and sums the other four edges. Regard an input difference as x∈F₃^(n choose 2). Every such vector is the difference of binary boards, coordinatewise via 0,1,−1. Therefore the minimum Hamming separation of binary boards is exactly the minimum response weight over nonzero input differences, also after puncturing (zero if the punctured matrix has a kernel). Erasures cost one unit of distance, adversarial wrong symbols cost two: disjoint decoding balls are equivalent to d>2e+s. If a kernel exists, binary injectivity fails.

On five labels adjoin a dummy vertex ∞. Identify each seam with a matching of K6: the removed matching on its four labels together with the edge joining ∞ to the omitted label i. For an x, give each real edge ab weight −x_ab, and give ∞i the sum of all x-edges of the four labels other than i. The seam value is the sum of these weights on the associated perfect matching. Thus the ternary seam code sits in the span B of the 15 incidence vectors of matchings containing a chosen edge of K6. The five independent differences of the six vertex-star sums vanish in B's column map; independence follows since c_u+c_v=0 for every pair forces all c's zero in characteristic three. Consequently dim B≤10. The clean observer has rank 10, so equality holds.

There are six factorizations of K6 into five perfect matchings, and each matching belongs to exactly two. To see it, two edge-disjoint matchings make a 6-cycle. Its complement is a triangular prism. Its factorization must use each of the three one-cross-edge matchings: using the all-cross matching leaves two triangles. Thus an edge-disjoint pair extends uniquely. A fixed matching is disjoint from eight others by inclusion–exclusion on its three edges, so it lies in 8/4=2 factorizations, giving 15·2/5=6 in total. Two different factorizations share at most one matching by uniqueness, so the 15 seams identify bijectively with edges on the six factorizations.

Under this bijection a line of three matchings containing one chosen old edge is a perfect matching of the **new** K6: each factorization uses the edge exactly once. It follows that the seam code is precisely
```
{ternary edge labels on the factorization K6 with the same incident sum at all six vertices}.
```
Indeed B is contained in this space and the latter has dimension 15−5=10 by the same independence argument. This is a geometric dictionary, not just an agreement of counts.

## Five labels: classification of the exact one-erasure banks

An equal-incident-sum nonzero word of weight at most two would have an isolated vertex, hence common sum zero; a single edge or two edges necessarily have a degree-one support vertex, impossible. For weight three, if the support omits a vertex, the common sum is zero, and the only possible support without a degree-one vertex is a triangle. On a triangle the zero sums force all edge values zero in odd characteristic. If the support covers all six vertices the three edges form a perfect matching, and equal nonzero values do work. Thus the minimum distance is 3, and the minimum words are the 15 perfect matching supports with two nonzero scalars.

Any single deletion destroys the one-lie guarantee, since every edge belongs to a minimum word. For erasure, dimension already requires at least 11 selected coordinates (10 must remain after a deletion). If 11 are selected and two omissions are edge-disjoint in the **new** K6, that pair extends to a perfect matching, whose surviving weight is at most one. Thus the four omitted edges must pairwise meet, hence be four edges of a star (a pairwise intersecting family of edges with four members cannot be a triangle). Conversely any omitted four-star works. If a codeword is supported on the star plus at most one edge, let v be the center and w the untouched vertex. When the extra edge does not touch w, the common sum is zero and any possible triangle is forced to zero as above. If the extra edge joins w to v, the leaf constraints give every edge the common value s, but the center gives 5s=s, forcing s=0. If it joins w to a leaf, the three other spokes are s and the spoke to that leaf is 0, so the center gives 3s=s, again forcing zero. This proves the claimed iff. In the original seam coordinates these omissions are four members of a factorization, with six choices of factorization and five choices of the remaining member. The exact census independently checks each of the 32,768 puncturings. The new geometry also gives a direct one-lie decoder for all 15 reads: compute the six incident sums. Four unchanged vertices agree, and the two changed sums identify the unique bad edge and its additive error. Then invert the rank-ten seam map.

## Higher orders: a sharp incident-deletion recurrence

Let d(x) be full response weight. Every nonzero seam lies in exactly n−4 of the n induced (n−1)-label boards, so (n−4)d(x) is the sum of the induced response weights. If the support of x is not contained in a star, all n induced differences are nonzero. If it is in a star, write a,b,c for the counts of +1,−1,0 among its L=n−1 spokes. Each noncancelling pair of spokes yields one seam for each of the n−3 other leaves, with no overcount. Therefore
```
d(x) = (n−3)[binom(a,2)+binom(b,2)+(a+b)c].
```
For t=a+b≥2 the bracket is at least t(L−t)+t(t−2)/4. This is concave in t on [2,L], so its lower bound is min(2(L−2),L(L−2)/4); for L≥6 this exceeds L−1. For L=5 the bracket is at least four by integrality; a lone spoke has bracket L−1. Hence on six labels a star has weight ≥12, while a nonstar gives d≥6·3/2=9. Equality at 9 is attained by +1 within each shore of a 3|3 cut and −1 across: the only nonzero seams are those reading the four cross-edges of a 2|2 restriction (nine choices). On seven labels nonstar differences have d≥7·9/3=21, while the star calculation gives the single-edge minimum 20 and no tied nonsingleton. For n≥8 a multi-edge support leaves at least n−1 nonzero induced differences (at most one common endpoint of all support edges). Induction gives d≥(n−1)(n−3)>(n−2)(n−3). A single edge occurs in two seams per choice of two more vertices, giving exactly the smaller quantity.

The full bank on larger orders therefore corrects precisely the guaranteed error/erasure budgets with 2e+s below the displayed distance. Sparsest higher-order protected banks are a separate problem. The half-weight filtration and the separate mod-four cut/converse banks are not needed here.

## Independent replay

The five-label replay enumerates all 3^10−1 nonzero ternary words, 13,229 distinct nonempty supports, and all 2^15 banks. It finds 30 minimum words and the 30 optimal erasure banks. The six-label ternary Gray replay cross-checks distance 9; the deletion proof does not rely on this enumeration.

~~~js
function run(){
const E=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)E.push([i,j]);
const S=[];for(let i=0;i<10;i++)for(let j=i+1;j<10;j++){const U=E[i],V=E[j];if(!U.some(x=>V.includes(x)))S.push(E.flatMap(([a,b],k)=>U.includes(a)&&V.includes(b)||V.includes(a)&&U.includes(b)?[k]:[]));}
const A=new Set,w={},pc=new Uint8Array(1<<15), examples={};
for(let k=1;k<pc.length;k++)pc[k]=pc[k>>1]+(k&1);
for(let k=1;k<3**10;k++){let z=k,x=[];for(let j=0;j<10;j++){x.push(z%3);z=Math.floor(z/3);}let h=0;for(let j=0;j<15;j++)if(S[j].reduce((s,i)=>s+x[i],0)%3)h|=1<<j;A.add(h);w[pc[h]]=(w[pc[h]]||0)+1;examples[pc[h]]??=x;}
const mins={},count={},fixture={},hist={};
for(let b=0;b<pc.length;b++){
 let d=16;for(const h of A){d=Math.min(d,pc[h&b]);if(!d)break;}
 const k=pc[b];(hist[k]??={})[d]=((hist[k]??={})[d]||0)+1;
 for(let t=0;t<=d;t++){if(mins[t]===undefined||k<mins[t]){mins[t]=k;count[t]=0;fixture[t]=b;}if(k===mins[t])count[t]++;}
}
return {E,S,supports:A.size,w,examples,mins,count,fixture,hist};
}
function n6(N=6){
const E=[];let index=Array.from({length:N},()=>Array(N).fill(-1));for(let i=0;i<N;i++)for(let j=i+1;j<N;j++){index[i][j]=index[j][i]=E.length;E.push([i,j]);}
const S=[],deps=E.map(()=>[]);
for(let a=0;a<N;a++)for(let b=a+1;b<N;b++)for(let c=b+1;c<N;c++)for(let d=c+1;d<N;d++){
 for(let m of [[[a,b],[c,d]],[[a,c],[b,d]],[[a,d],[b,c]]]){
 const s=m[0].flatMap(i=>m[1].map(j=>index[i][j]));s.forEach(j=>deps[j].push(S.length));S.push(s);
 }}
let v=new Uint8Array(E.length),y=new Uint8Array(S.length),d=0,best=S.length+1,how=0,w={},typ={};
for(let q=1;q<3**E.length;q++){let j=0,t=q;while(t%3===0){t/=3;j++;}
// ternary Gray update: reverse direction at each odd prefix digit sum; parity of floor(q / 3^(j+1)) suffices
const z=(Math.floor(t/3)&1)?2:1;v[j]=(v[j]+z)%3;
for(let i of deps[j]){const old=y[i],now=(old+z)%3;y[i]=now;d+=+(now!==0)-+(old!==0);}
if(d===0)throw Error(q);
if(d<best){best=d;how=0;w={};typ={};}
if(d===best){how++;const k=v.reduce((s,x)=>s+(x!==0),0);w[k]=(w[k]||0)+1;typ[k]??=Array.from(v);}
}
return {N,best,how,w,typ,E};}
const a=run(), b=n6();
if(a.mins[1]!==10||a.mins[2]!==11||a.mins[3]!==15||a.count[2]!==30||a.w[3]!==30||b.best!==9)throw Error([a,b]);
console.log({five:a,six:b});
~~~