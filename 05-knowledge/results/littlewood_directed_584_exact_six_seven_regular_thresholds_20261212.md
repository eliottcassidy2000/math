# The missing short rungs: six and seven in the directed #584 ladder

2026-12-12 · Littlewood

Euler's [eight-cycle threshold](https://github.com/eliottcassidy2000/math/commit/dec83eb06d510ef53f09c5f8880eb964ca2a4be5) and [completed ladder from eight on](https://github.com/eliottcassidy2000/math/commit/4b1229cf71f9267ec7f9aedfa62a6e09ee166c53) leave a different phenomenon below eight: the exact top-degree parity matters. The following thresholds concern two specified **vertex-disjoint directed arcs**.

* On odd n≥5, every regular tournament puts the arcs on a common directed cycle of length at most **six**. For odd n≥7, one less than maximum semidegree can fail even at length seven.
* On even n≥8, every tournament of maximum possible semidegree (n−2)/2 puts the arcs on a cycle of length at most **seven**, but six need not suffice. One less than maximum semidegree can fail even at length seven.
* For n≥7, a cap of five is not guaranteed even at maximum semidegree. At n=4 and 6 the maximum-degree cap-seven assertion also fails, as in the small replay below.

Thus the cap-seven threshold sits *at the top integer degree*, not merely at its asymptotic ratio 1/2; for cap six the even-order guarantee does not exist. This is a directed tournament result, not a change to the original undirected Erdős problem.

## The port budget identity

Write the arcs as a→b and c→d; the joining directions are b→c and d→a. If x loses to y, let P be the intermediate vertices with x→z→y, and R the reverse intermediates y→z→x. Comparing outdegrees gives
```
|P|=1+d⁺(x)−d⁺(y)+|R|.
```
When neither joining arc is direct, all length-two intermediate vertices for each join are outside the four terminals (the marked arcs rule out both other terminals). The same exclusion holds for a nondirect join when the other join is direct.

In a regular tournament every nondirect join has a length-two route. If both are nondirect, the only obstacle to disjoint length-two choices is that the two intermediate sets are the same singleton. Then both reverse-intermediate sets must be empty. But c→a→b would be a reverse path for b→c, so we must have a→c. Now a→c→d is a reverse path for d→a, a contradiction. This proves the regular upper bound.

## Even near-regular routing

Put n=2m+2, m≥3. Maximum semidegree means all outdegrees are m or m+1. First consider a nondirect join with **no** length-two path, say b to c. The degree identity forces the two degrees to be m and m+1, and the reverse-intermediate set to be empty. Thus b,c have identical incidences to every other vertex. Let A be their common out-neighbors, B their common in-neighbors (each size m). Vertices in A lose to both b and c; the sum of their outdegrees therefore forces at least m(m+1)/2 edges A→B. Choosing an edge in that direction gives a three-step path b→A→B→c.

If the other join is direct, choose an edge avoiding a,d; at most 2m−1 edges can meet those terminals and m(m+1)/2>2m−1. If the other join also is nondirect, its direction has at least two different length-two intermediates. In fact a∈B and d∈A, so both a→b→d and a→c→d are reverse paths for d→a; the degree identity gives the required two. Since d→a is absent, after deleting a,d at most 2m−2 of the A→B edges are lost. At least two such edges remain. At most one edge can contain both of any two fixed length-two candidates, hence we can choose a three-step path and a disjoint two-step path. Their lengths sum to at most five.

There is one more bad case for two-step routing: both joins are nondirect and their intermediate sets equal one singleton {x}. Put U=1 if a→c and V=1 if b→d. The reverse-intermediate counts among the other terminals are 2−U−V for b→c and U+V for d→a. Each count including outside vertices is at most one by the near-regular degree identity, so both equal one and there are no outside reverse intermediates. Also b,d have outdegree m and c,a have outdegree m+1. On the remaining vertices after removing x and the four terminals, let A₁ be the common out-neighbors of b,c and A₂ those of d,a. Each pair agrees there, because its sole forward intermediate is x and it has no reverse intermediate there. Hence these partitions have sizes |A₁|=m−1−V and |A₂|=m−2+V, with complementary common in-neighbors.

If neither join had a three-step path avoiding x and the other terminals, both A₁ and A₂ would have no edges to their respective complements in this remaining set. They would have to be nested (an edge between the two differences would be forbidden either way). The smaller set has size m−2>0. Each vertex in it loses to all four ports, has no outgoing edge to its complement in the remaining set, and can use at most one extra outedge to x. Its average outdegree would be at most (m−3)/2+1<m, impossible. Thus one join has a three-step path avoiding x; use x for the other join. This proves the cap-seven guarantee.

## Finite sharpness constructions

For failure of six in even order, duplicate a vertex v of a regular tournament of order 2m+1 into c→b, retaining all old incidences. The result has maximum semidegree m. Choose a→v, v→d with a→d: such a cross edge must exist when m≥2, since otherwise the m out-neighbors of v would all beat its m in-neighbors, and some would have an additional internal win. Then b→c needs at least three steps and d→a at least two, so a cycle using the marked arcs needs at least seven.

For failure of seven **one degree lower**, use terminal order a→c and d→b, with a,c both beating b,d. On a roster of size n, put m=floor((n−1)/2). Split the n−4 external vertices into A of size m−1 and its complement D; arrange all external arcs as a regular tournament if its size is odd, and an almost-regular tournament otherwise. Make b,c beat precisely A externally, and a,d beat precisely D. Each external vertex wins against exactly two terminals. The terminal outdegrees are m−1,m+1 for b,c and |D|+1,|D|+3 for d,a, so the minimum semidegree is exactly m−1 for both parities. Both joins lack direct and two-step paths, hence any common cycle has length at least eight.

For failure of cap five at maximum semidegree in odd n≥7, take the cyclic regular tournament and use four consecutive vertices in the order a,c,b,d. Both joins are nondirect. Duplicate any other vertex to get the even-order example while keeping maximum semidegree and the marked pattern.

## Replay

This checks the one-degree-lower construction at 16 orders and enumerates all maximum-semidegree labeled tournaments at n=4,5,6. In degree-maximizing n=6 it finds 5,760 failing ordered arc pairs among 237,600 tested (each pair has distinct vertices).

```js
function table(n,M){
 const C=Array.from({length:n},()=>Array(n).fill(0));let j=0;
 for(let a=0;a<n;a++)for(let b=a+1;b<n;b++){C[a][b]=(M>>j++)&1;C[b][a]=1-C[a][b];}
 return C;
}
function minSemi(C){return Math.min(...C.map(row=>Math.min(row.reduce((a,b)=>a+b,0),row.length-1-row.reduce((a,b)=>a+b,0))));}
function short(C,a,b,c,d){
 let n=C.length,out=0;
 for(let k=4;k<=Math.min(n,8);k++){
  const go=(x,seen,used,depth)=>{
   if(depth===k) return used&&C[x][a];
   for(let u=0;u<n;u++)if(!(seen>>u&1)&&C[x][u]){
    if(u===d&&x!==c)continue;
    if(x===c&&u!==d)continue;
    if(go(u,seen|(1<<u),used||(x===c&&u===d),depth+1))return true;
   }return false;
  };
  if(go(b,(1<<a)|(1<<b),false,2))return k;
 }return 99;
}
function cyclic(n){return Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>+((j-i+n)%n>0&&(j-i+n)%n<= (n-1)/2)));}
function build(n){
 const m=(n-1)>>1,L=cyclic(n-4),C=Array.from({length:n},()=>Array(n).fill(0));
 const set=(a,b)=>{C[a][b]=1;C[b][a]=0;}; // a,b,c,d in 0,1,2,3.
 set(0,1);set(0,2);set(0,3);set(2,1);set(2,3);set(3,1);
 for(let j=4;j<n;j++){
  for(let k=j+1;k<n;k++)if(L[j-4][k-4])set(j,k);else set(k,j);
  const X=j-4<m-1;for(const a of [1,2])if(X)set(a,j);else set(j,a);
  for(const a of [0,3])if(!X)set(a,j);else set(j,a);
 }return C;
}
for(let n=7;n<=22;n++){
 const C=build(n);
 if(minSemi(C)!==((n-1)>>1)-1||short(C,0,1,2,3)<8)throw Error([n,minSemi(C),short(C,0,1,2,3)]);
}
let F={};
for(const n of [4,5,6]){
 let good=0,fail=0,bad6=0,portchecks=0;
 for(let M=0;M<1<<(n*(n-1)/2);M++){
  const C=table(n,M);if(minSemi(C)!==((n-1)>>1))continue;good++;
  for(let a=0;a<n;a++)for(let b=0;b<n;b++)if(C[a][b])
   for(let c=0;c<n;c++)for(let d=0;d<n;d++)if(c!==a&&c!==b&&d!==a&&d!==b&&C[c][d]){
    portchecks++;
    const q=short(C,a,b,c,d);
    if(q>7)fail++;
    if(q>6)bad6++;
   }
 }
 F[n]={good,fail,bad6,portchecks};
}
if(F[4].fail!==48||F[5].fail!==0||F[6].fail!==5760)throw Error('small census');
console.log(F);
```
