# Mixed terminal-band tolls without specifying the word

[Prescribed mixed words](https://github.com/eliottcassidy2000/math/blob/4f0cbc5083faa66fc230bc9244ba840b93b27561/research/heraclitus_gilbreath_nineteen_uniform_toll_and_mixed_seasonal_rotation_20261215.md) can give different spans at identical counts. Here the residue word is **not specified at all**: only a two-letter alphabet is imposed and, if available, a count of the second letter. This is a finite-state constraint on actual consecutive-prime bands, not a claim that the mixed-parity wall route necessarily has this alphabet.

Let W=1155, M=2^k with k≥2. For a prime band all of whose vertices exceed 11, suppose its half-gaps are 1+b_i+M t_i with b_i∈{0,1} and t_i≥0. Write L for its length, S for sum(t_i), and B for sum(b_i). For all phases,

    13 S >= 5 L - 81.

On phase k≡6 mod 60 the price of even letters can also be kept:

    2 S - B >= L - 20.

In a balanced band B≈L/2, the latter forces S≥3L/4−O(1). Neither lower bound follows from applying the all-ones toll to both types. At phase 8 there is a mixed 104-edge wheel cycle of quotient sum 40 and 51 even half-gap letters; consequently the unrestricted-order uniform coefficient 5/13 is sharp on this wheel. In phase 6 a 59-edge cycle with S=35 and B=11 makes the affine slope in the second formula sharp. These are wheel cycles, not certified consecutive primes.

## From arbitrary words to two outgoing edges per state

For each letter separately and each wheel state u, store its least nonnegative quotient t that reaches another unit v=u+2(1+b+Mt) modulo W. For a **fixed** letter word, taking those least quotients minimizes the terminal lift on the integer line: after i letters, all paths from the same start have the same residue modulo 2M. If one lift is smaller, the old larger lift's next choice is still a legal candidate above the smaller lift, in the same required residue. So the greedy endpoint is least by induction. The sum of b is unchanged, and the endpoint determines S. Thus to minimize dS+aB with d>0 over all words, it suffices to allow either of the two least-quotient transitions at each step. This argument does not discard the type count, and is not the claim that choosing the smaller of the two letters greedily gives an optimum.

On the resulting labeled graph, for integer coefficients a,d,p,q find h such that q(d t + a b)≥p+h(v)−h(u) on each retained edge. Telescoping proves q(dS+aB)≥pL−C with C the largest deficit over all greedy walks. Compute h by initializing distances to zero at every vertex and relaxing the scaled costs q(d t+a b)−p. If the resulting potential verifies every edge, no negative cycle exists. The least value of h gives the greatest deficit because any shortest path can discard nonnegative cycles and has at most |V|−1 edges. Therefore the reported C is exact on the wheel (using the declared units for p and q). A tight cycle certifies the slope.

## Exact uniform supports and finite constants

Every row states q(dS+aB) ≥ pL−C, with rational slope p/q shown. The last tuple is (length, quotient sum, second-letter count) of a tight cycle in the displayed exponent phase.

| a | d | p/q | C | tight phase | cycle |
|---:|---:|---:|---:|---:|---:|
| -2 | 1 | -8/7 | 28 | 7 | (77,44,66) |
| -1 | 1 | -2/7 | 35 | 7 | (77,44,66) |
| -1 | 2 | 16/91 | 1229 | 8 | (91,40,64) |
| 0 | 1 | 5/13 | 81 | 8 | (104,40,51) |
| 1 | 2 | 11/10 | 80 | 10 | (20,9,4) |
| 1 | 1 | 13/20 | 109 | 10 | (20,9,4) |
| 2 | 1 | 7/9 | 47 | 46 | (63,35,7) |

In phase k≡6 mod 60 alone:

| a | d | p/q | C | tight phase | cycle |
|---:|---:|---:|---:|---:|---:|
| -2 | 1 | -11/12 | 103 | 6 | (36,35,34) |
| -1 | 1 | 1/36 | 343 | 6 | (36,35,34) |
| -1 | 2 | 1/1 | 20 | 6 | (59,35,11) |
| 0 | 1 | 7/12 | 83 | 6 | (60,35,10) |
| 1 | 2 | 4/3 | 25 | 6 | (60,35,10) |
| 1 | 1 | 3/4 | 9 | 6 | (60,35,10) |
| 2 | 1 | 57/65 | 399 | 6 | (130,88,13) |

The retained band sum improves bounds only once such marks are proved to exist in the actual gap array. In particular the odd two-unit anchored route was already [excluded without a cap](https://github.com/eliottcassidy2000/abstract-structures/blob/cb665889ef48a52ff4f7cfe0b37ea9323e381e55/cards/marked-ray-escape/gilbreath-two-unit-mersenne-reverse-word.md#unconditional-exclusion-of-every-odd-two-unit-first-failure). A later step should derive the real high-toll mixed collar instead of assuming the alphabet. None of the three uniform prime benchmarks is established here.

## Executable certificate

```js
function proveMixed(entries, only = null) {
 const W=1155, gcd=(a,b)=>b?gcd(b,a%b):a,A=Array.from({length:W},(_,i)=>i).filter(x=>gcd(x,W)===1),n=A.length;
 const id=new Int16Array(W).fill(-1); A.forEach((x,i)=>id[x]=i);
 let m=1,k=0;const out=entries.map(()=>[]);
 do {
  const E=[];
  for(let u=0;u<n;u++)for(let b=0;b<2;b++){
    let v=(A[u]+2*(1+b))%W,t=0;
    while(id[v]<0){v=(v+2*m)%W;t++;}
    E.push([u,id[v],t,b]);
  }
  if(only===null || k===only) entries.forEach(([a,d,p,q],j)=>{
   const h=new Int32Array(n);
   const edges=E.map(([u,v,t,b])=>[u,v,q*(d*t+a*b)-p,t,b]);
   for(let i=1;i<n;i++){
     let move=false;
     for(const [u,v,c] of edges)if(h[u]+c<h[v]){h[v]=h[u]+c;move=true;}
     if(!move)break;
   }
   const G=Array.from({length:n},()=>[]);
   for(const [u,v,c,t,b] of edges){
     if(h[u]+c<h[v])throw Error("negative cycle at "+[k,j]);
     if(h[u]+c===h[v])G[u].push([v,t,b]);
   }
   const mark=new Int8Array(n),stack=[],walk=[];let cycle=null;
   function visit(u){
     mark[u]=1;stack.push(u);
     for(const [v,t,b] of G[u]){
       if(mark[v]===1){const i=stack.lastIndexOf(v);cycle=[...walk.slice(i),[u,v,t,b]];return true;}
       if(!mark[v]){walk.push([u,v,t,b]);if(visit(v))return true;walk.pop();}
     }
     mark[u]=2;stack.pop();return false;
   }
   for(let i=0;i<n&&!cycle;i++)if(!mark[i])visit(i);
   const H=-Math.min(...h);
   out[j].push([k,H,cycle&&[cycle.length,cycle.reduce((s,x)=>s+x[2],0),cycle.reduce((s,x)=>s+x[3],0)]]);
  });
  k++;m=2*m%W;
 }while(m!==1);
 return out;
}
for (const [entries,only] of [[[[-2,1,-8,7],[-1,1,-2,7],[-1,2,16,91],[0,1,5,13],[1,2,11,10],[1,1,13,20],[2,1,7,9]],null],[[[-2,1,-11,12],[-1,1,1,36],[-1,2,1,1],[0,1,7,12],[1,2,4,3],[1,1,3,4],[2,1,57,65]],6]]) {
 const result=proveMixed(entries,only);
 for(const r of result){
   if(!r.some(x=>x[2]))throw Error("missing attaining cycle");
   console.log(Math.max(...r.map(x=>x[1])),r.filter(x=>x[2]));
 }
}
```
