# Takagi gaps make arbitrary first-gap filters expensive

**PROVED.** An arbitrary Boolean filter on original gaps can require Ω(nK) predicate queries even when the old edge is hole-free, has maximum driver K, and has a constant-run encoding of length O(log K). This matches the worst-case predicate count in the [first-core-entry algorithm](https://github.com/eliottcassidy2000/math/blob/bb04239445e1bb2501d648e3ac984834970fa3e2/research/gilbreath-two-append-first-core-entry-arbitrary-gap-filter.md). It does not contradict the [run-compressed unfiltered veto](https://github.com/eliottcassidy2000/math/blob/2e0d4093a004d0e1fcffd737d3fb1bd585d5de86/research/gilbreath-two-append-exact-run-compressed-veto.md) or the [repeated-motif algorithm](https://github.com/eliottcassidy2000/math/blob/21f669713731f7a3f0405ac55f947069ecb4a384/research/gilbreath-exact-two-append-veto-repeated-motif-compression.md): the independent gap predicate is where compression is lost.

## One marked gate with a fractal set of bad inputs

Take K=2^r, K≥8, and old edge
```
a = (K repeated m times, K, K/2, K/4, ..., 2, 1).
```
Its old interval is hole-free: each descending power is exactly one plus the mass of its remaining tail, and the extra K's only have more mass behind them. The old ceiling is (m+2)K.

At the marked K after the first m drivers, let the new orbit's entering value be v∈[0,K]. Put y=K−v, and let z_j be the output after the j-th following driver K/2^j. For 0≤y≤K the fold orbit satisfies
```
z_j = dist(y, (2Z+1) K/2^j),
K/2^j - z_j = dist(y, (2K/2^j) Z).
```
For j=1 this is the distance to the midpoint of [0,K]. Inductively the next half-size fold places its zeros at the two midpoints between an old zero and its adjacent maxima, exactly the next odd-multiple lattice. All functions are triangular between these zeros and maxima. Consequently the tail mass after y is K−1−D_K(y), where
```
D_K(y) = sum_{s=1}^r dist(y, 2^s Z).
```
The marked gate is an interior position (m≥1), so it creates a *positive* next-gap hole exactly when its excess exceeds one. Its excess before subtracting the unit of slack is v−y−(K−1−D_K(y)) = 1 + D_K(y)−2y. The test is therefore **D_K(y)>2y**. Dividing by K gives the usual dyadic tent sum at an integer dyadic mesh; higher terms vanish identically on that mesh.

For y in the first quarter, the largest two tents sum to 2y, and the remaining sum is positive exactly away from its endpoints. For K/4≤y<K/2 the two tents sum to K/2, leaving precisely the same strict inequality with size K/4 and input y−K/4. In the upper half D_K(y)≤K−1≤2y. Thus the number of bad integer inputs at this one gate is
```
B(K) = K/4−1 + B(K/4)  (K≥4),       B(1)=B(2)=0,
     = floor(K/3) − floor(log_4 K).
```
The limiting set of normalized inputs is the disjoint union obtained by repeatedly mapping (0,1/4) by x↦1/4+x/4. Its length is 1/3. Unlike plain parity or wheel phase, the tent sum retains the integer charges on the whole descending fold. This is a literal dyadic self-similarity of a bad-gap readout, not a statement about the distribution of actual first gaps.

## Transfer back to original gap labels and lower bound

For each j=0,…,m−1 consider original half-gaps x=jK+u with 1≤u<K. The first j K-folds just subtract K. Each remaining one of the first m folds reflects the core by u↦K−u. Hence v runs bijectively over 1,…,K−1 in each original block. The marked gate alone therefore produces m B(K) bad **original** gap labels, all strictly under the old ceiling. Other gates may add bad labels; the count above does not claim they cannot.

To decide whether any allowed bad first gap exists, a deterministic exact oracle algorithm must query every one of these labels on the all-rejected predicate. If an unqueried bad label were the only accepted input, the transcript would be identical and the answer different. With m≥r, the edge length is n=m+r+1, and m B(K)=Ω(nK) uniformly for growing K. No assumption about the computational cost of deciding the predicate itself appears. For a structured arithmetic predicate, such as membership in a single interval, the lower bound does not apply. This formal edge is not offered as a consecutive-prime edge. The [capped-gap wheel card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/capped-gap-wheel-component-missing-residue.md) makes the complementary distinction: structure in the admissible labels can support safe pruning, whereas an unrestricted oracle carries no such structure.

## Exact replay (JavaScript)

```js

function step(a,x){const b=[x];for(const y of a)b.push(Math.abs(b.at(-1)-y));return b}
function hf(a,pos=false){let r=1;for(let j=a.length-1;j>=0;j--){if(a[j]>r+Number(pos&&j===0))return false;r+=a[j]}return true}
function bad(a){let b=[];for(let x=1;x<=1+a.reduce((a,b)=>a+b,0);x++)if(!hf(step(a,x),true))b.push(x);return b}

for(const K of [8,16,32,64,128,256])for(let m=1;m<=5;m++){
 const tail=[];for(let t=K/2;t>=1;t/=2)tail.push(t);
 const a=Array(m+1).fill(K).concat(tail), badLabels=new Set(bad(a));
 const labelCount=Math.floor(K/3)-Math.floor(Math.log2(K)/2);
 if(!hf(a))throw Error("old edge");
 let B=0;
 for(let y=0;y<=K;y++){
   const D=tail.reduce((s,t)=>{const v=y%(2*t);return s+Math.min(v,2*t-v)},0);
   const z=step(tail,y).slice(1), S=z.reduce((i,j)=>i+j,0);
   if(S!==K-1-D)throw Error("tent identity");
   if(D<=2*y)continue;
   B++;
   for(let j=0;j<m;j++){
     const v=K-y, u=(m-j)%2?K-v:v, x=j*K+u;
     if(!badLabels.has(x))throw Error("missing label");
   }
 }
 if(B!==labelCount)throw Error("fractal count");
}
```
