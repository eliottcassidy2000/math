# Exact first-difference amplitudes price a different Gilbreath wheel threshold

In the [first excluded wheel-15 word](https://github.com/eliottcassidy2000/math/blob/b83ef062c665de98d4978ceaa17d8d7ec87e00d4/research/gilbreath-minimal-gap-cap-and-first-square-precision-witt-pentagons.md), one larger absolute difference can repair a prescribed residue word. This asks a different question: **what half-gap cap permits arbitrarily long tapes if no larger difference is allowed, even when the residue word may vary?** Exact amplitude 1 or 2 is substantially more restrictive than a fixed absolute-difference residue modulo 3.

Let W be a product of distinct odd primes and consider increasing odd points x_j coprime to W, with half-gaps g_j in [1,B]. The exact amplitude-d branch means |g_(j+1)−g_j|=d at every step here. It produces an interior zero row one absolute-difference iteration after the constant row of amplitude d. This is not control of the global wall entry: at a finite run the domain of the zero row shrinks. See [Odlyzko's finite prime computation](https://www-users.cse.umn.edu/~odlyzko/doc/arch/gilbreath.conj.pdf), especially its separate cooling-depth statistic, and the [archive's distinction between wheel legality and cooling](https://github.com/eliottcassidy2000/abstract-structures/commit/3082658b6ca0fb41a8f17cbaf81e75c97b18b482).

| Wheel primes through | Exact 1: first cap | Longest candidate tape one below | Exact 2: first cap | Longest candidate tape one below |
|---:|---:|---:|---:|---:|
| 3 | 2 | 2 | 4 | 4 |
| 5 | 4 | 8 | 8 | 14 |
| 7 | 11 | 46 | 22 | 52 |
| 11 | 13 | 144 | 26 | 214 |
| 13 | 28 | 802 | 56 | 802 |
| 17 | 49 | 6448 | 98 | 6448 |

For contrast, the unrestricted residue-1/2 caps at wheel 13 are [11 and 13](https://github.com/eliottcassidy2000/math/blob/21b5e1d9a26f183c8f609f2ca69f3851eeabc104/research/gilbreath-common-residue-wheel-gap-caps-and-cycle-thresholds.md), and at wheel 17 [13 and 14](https://github.com/eliottcassidy2000/math/blob/46f2a99a000c81c703b6811e2ea9a0547c18483e/research/gilbreath-common-residue-wheel17-thresholds-and-linear-prime-fence.md). Below the exact-amplitude threshold there is a uniform need for repeated repairs, not just a first exception:

| Wheel through | Residue branch | Its least indefinite cap | At that cap, every block of this many consecutive differences contains a larger one |
|---:|---:|---:|---:|
| 13 | 1 | 11 | 74 |
| 13 | 2 | 13 | 37 |
| 17 | 1 | 13 | 65 |
| 17 | 2 | 14 | 37 |

For example, at wheel 17 and cap 13, a residue-1 tape with N successive absolute differences has at least floor(N/65) differences greater than 1. At wheel 17 and cap 14, the corresponding residue-2 bound is floor(N/37) differences greater than 2. These are lower bounds on the frequency of nonminimal differences, not claims that the frequency lower bounds are attained. They complement the [all-prime repair of a fixed 19-letter word](https://github.com/eliottcassidy2000/math/blob/eb04d594ee58fa3f5cc9e231ec5d88fab9376dc7/research/gilbreath-first-wheel105-word-all-prime-one-defect-repair.md); the periods need not use that word.

## Proof and independent certificate

Keep a state (u,g) precisely when u and u−2g are units modulo W and 1≤g≤B. It records the right end and the **actual** last half-gap. From it one may move to (u+2h,h) if h=g±d is in range and the new endpoint is a unit. This graph is both necessary and sufficient: lift the first endpoint to a sufficiently large positive odd integer and then add 2h at every move. Positivity of increments preserves the order, and all residues match. Thus a directed cycle is equivalent to indefinitely repeatable wheel survival. Without a cycle, the maximum number of states on a path is the maximum number of gaps; add one to get prime-candidate vertices. A path with G gap states has G−1 first differences, which gives the defect-frequency theorem above by partitioning the difference sequence into disjoint blocks of G.

At W=255255 the first exact-1 cycle produced by DFS has 10,730 states and advances by 510,510 integers, the least possible positive displacement since W is odd and every actual increment is even. The first cap is certified independently by the full indegree and longest-path replay below. Doubling the gap word and doubling its point residues (then choosing odd integer representatives) gives a cap-98 amplitude-2 cycle; the graph rules out *both* odd and even gap words at cap 97. Do not establish the lower bound merely by dividing the gaps by two: odd gap words are legal candidates before the check. The same scaling already supplies the upper bounds throughout the table.

A resident point residue, previous gap, decay of the alternating center, and local amplitude label are not interchangeable. The [marked wheel-cut atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/8199c75a1cc729fe7303c92e1f8f9f7893076017) previously detected arbitrary gap alphabets by a one-winding certificate; the extra rule here is at the requested **amplitude**, not merely a membership constraint on each gap. The present cap bounds are necessary for actual prime bands whose primes are larger than the wheel primes. Infinite survivors are integer wheel tapes, not prime bands. In particular this does not contradict [admissibility of arbitrarily long alternating bands when the cap grows](https://github.com/eliottcassidy2000/math/blob/06424be0aab4801769995ef654e8559882c96749/research/gilbreath-alternating-unit-band-sharp-primorial-and-dickson.md).

## Standalone replay

Kahn's algorithm removes the actual zero-indegree vertices. If some vertices remain there is a cycle; if none remain then each recorded path count is exact because all incoming edges have already been processed. The false-start restriction u−2g being a unit is imposed both when introducing a vertex and when counting its potential predecessors.

```js
function exact(W,B,c){
 let U=[], at=new Int32Array(W).fill(-1); function gcd(a,b){return b?gcd(b,a%b):a;}
 for(let i=1;i<W;i++)if(gcd(i,W)===1)at[i]=U.push(i)-1;
 const N=U.length*B,I=new Uint8Array(N).fill(255),q=new Int32Array(N),d=new Int32Array(N);
 let end=0,total=0,h=0,out=0;
 for(let i=0;i<N;i++){
   const x=U[Math.floor(i/B)],g=i%B+1,y=((x-2*g)%W+W)%W;
   if(at[y]<0)continue;
   I[i]=Number(g>c&&at[((y-2*(g-c))%W+W)%W]>=0)+Number(g+c<=B&&at[((y-2*(g+c))%W+W)%W]>=0);total++;
   if(I[i]===0){q[end++]=i;d[i]=1;}
 }
 while(h<end){
   const i=q[h++],x=U[Math.floor(i/B)],g=i%B+1;
   out=Math.max(out,d[i]);
   for(const k of [g-c,g+c]){
     if(k<1||k>B)continue;
     const j=at[(x+2*k)%W];if(j<0)continue;
     const t=j*B+k-1;
     d[t]=Math.max(d[t],d[i]+1);if(--I[t]===0)q[end++]=t;
   }
 }
 return {cycle:end!==total,maxGaps:end===total?out:null};
}
for(const [W,b1,g1,b2,g2] of [[3,2,1,4,3],[15,4,7,8,13],
    [105,11,45,22,51],[1155,13,143,26,213],[15015,28,801,56,801],
    [255255,49,6447,98,6447]]){
  for(const [d,b,g] of [[1,b1,g1],[2,b2,g2]]){
    const A=exact(W,b-1,d), B=exact(W,b,d);
    if(A.cycle||A.maxGaps!==g||!B.cycle)throw Error([W,d,b,g]);
  }
}
for(const [W,b,d,g] of [[15015,11,1,74],[15015,13,2,37],
                      [255255,13,1,65],[255255,14,2,37]]){
  const A=exact(W,b,d);if(A.cycle||A.maxGaps!==g)throw Error([W,b,d,g]);
}
```
