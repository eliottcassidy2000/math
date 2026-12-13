# A203069: fifth-order invisible-query terms and a shorter reset cutoff

The [connected inversion expansion](https://github.com/eliottcassidy2000/math/blob/83bbc89867fa4ef80686a8f85efa4189c038bec7/05-knowledge/results/a203069-connected-prime-query-coefficients-fourth-order.md), building on [Ramanujan's query transcript](https://github.com/eliottcassidy2000/math/blob/847a7d68f4891368e42f3d7f8a8a7eea814aca96/05-knowledge/results/ramanujan_a203069_prime_query_blind_spot_20261213.md), can use a gap cutoff of 48 rather than 128. This reduces the admissible connected five-blocker table to 120,929 patterns. Exactly fourteen give a nonzero fifth-order coefficient: eight affect the missed-prime count H (three positive and five negative), and ten affect the missed-sum count U. 

Add each coefficient times the actual prime tuple count with the indicated consecutive marked gaps, allowing other intervening primes. Add the lower orders exactly as before. The error is O(Y/log⁶Y) for both statistics. The fixed-order sieve expansion does not assert infinitude of even one indicated pattern.

| Gaps | H | U |
|---|---:|---:|
| 2, 4, 2, 10 | 0 | -1 |
| 2, 4, 2, 12 | 1 | -1 |
| 2, 4, 6, 6 | -1 | 0 |
| 2, 4, 6, 8 | 1 | -1 |
| 2, 4, 8, 6 | -1 | 0 |
| 4, 2, 4, 2 | -1 | 0 |
| 4, 2, 4, 6 | 1 | 0 |
| 4, 2, 4, 8 | 0 | 1 |
| 4, 2, 6, 4 | 0 | 1 |
| 6, 2, 4, 6 | 0 | 1 |
| 6, 2, 4, 8 | 0 | 1 |
| 6, 4, 2, 6 | -1 | 1 |
| 6, 6, 4, 2 | -1 | 1 |
| 6, 6, 6, 4 | 0 | 1 |

## The gap cutoff

Let p be the final blocker of a left block and p' the first of a right block. If p'−p≥50, the width-eight certificate rules out a query of p past step (p+17)/2, and rules out a query of p' before step (p'−15)/2. There are at least eight intervening clean steps. The reset after step (p+33)/2 leaves exactly the natural prefix used. The natural tail would query every odd sum at least p+34. In the combined feed the first possible departure from this tail occurs at the natural test of p', at index (p'+1)/2, so any later query is at least p'−16≥p+34. The right block therefore cannot restore a missed sum of the left block, all of which are at most p+32. All sums between p+34 and p'−2 are tested in the combined feed before any departure at the right block. This proves additivity of both statistics across the cut, not merely independence of the emitted blocks. Boolean inversion then gives zero for every disconnected coefficient, as in the fourth-order proof. The same proof applies to every wheel-compatible subset and to large actual clusters; the existing fixed-order error argument now uses connected six-tuples of diameter at most 240. At order five it is necessary to check the modulus 5 as well as 3 (the modulus 2 condition is built in).

## Replay

```js

const wheel=[3,5,7];
function admissible(A){return wheel.every(p=>new Set(A.map(s=>s%p)).size<p);}
const memo=new Map();
function profile(A){
 if(!A.length)return [0,0];
 let first=A[0];A=A.map(x=>x-first);
 const gap=A.findIndex((s,i)=>i>0&&s-A[i-1]>48);
 if(gap>=0){let a=profile(A.slice(0,gap)),b=profile(A.slice(gap));return [a[0]+b[0],a[1]+b[1]];}
 const k=A.join();if(memo.has(k))return memo.get(k);
 const end=A.at(-1)/2+24,used=new Uint8Array(end+10),seen=new Set(),B=new Set(A);
 let prev=-1,least=[0,1];
 for(let i=0;i<=end;i++){
  let p=i%2;while(used[least[p]])least[p]+=2;
  for(let y=least[p];;y+=2){
   if(used[y])continue;
   const s=prev+y+1;seen.add(s);
   if(B.has(s))continue;
   if(Math.abs(i-y)>8)throw Error("width:"+k);
   used[y]=1;prev=y;break;
  }
 }
 if(prev!==end||used.slice(0,end+1).some(x=>!x))throw Error("not reset:"+k);
 let U=0;for(let s=0;s<=2*end;s+=2)U+=!seen.has(s);
 const result=[A.filter(s=>!seen.has(s)).length,U];
 memo.set(k,result);return result;
}
function mob(A){
 let H=0,U=0;for(let mask=1;mask<1<<A.length;mask++){
  const S=A.filter((_,j)=>mask>>j&1),m=(A.length-S.length)%2?-1:1;
  const [h,u]=profile(S);H+=m*h;U+=m*u;
 }
 return [H,U];
}
function calc(k){
 const rows=[];let admiss=0;
 function visit(A,g){
  if(A.length===k){if(!admissible(A))return;admiss++;
   const [h,u]=mob(A);if(h||u)rows.push([...g,h,u]);return;
  }
  for(let d=2;d<=48;d+=2){const B=[...A,A.at(-1)+d];if(admissible(B))visit(B,[...g,d]);}
 }
 visit([0],[]);return {admiss,rows};
}
const result=[1,2,3,4,5].map(calc);

const expected=[{"admiss":1,"rows":[[0,1]]},{"admiss":24,"rows":[[4,0,-1],[6,1,-1]]},{"admiss":448,"rows":[[2,4,-1,0],[4,2,-1,1],[6,4,0,1],[6,6,-1,1]]},{"admiss":7680,"rows":[[2,4,6,0,-1],[2,4,8,0,-1],[4,2,6,1,-1],[6,2,4,1,0],[6,4,2,1,-1],[6,6,4,0,-1],[6,6,6,1,-1]]},{"admiss":120929,"rows":[[2,4,2,10,0,-1],[2,4,2,12,1,-1],[2,4,6,6,-1,0],[2,4,6,8,1,-1],[2,4,8,6,-1,0],[4,2,4,2,-1,0],[4,2,4,6,1,0],[4,2,4,8,0,1],[4,2,6,4,0,1],[6,2,4,6,0,1],[6,2,4,8,0,1],[6,4,2,6,-1,1],[6,6,4,2,-1,1],[6,6,6,4,0,1]]}];
if(JSON.stringify(result)!==JSON.stringify(expected))throw Error(JSON.stringify(result));
if(result[4].rows.filter(r=>r[4]>0).length!==3||result[4].rows.filter(r=>r[4]<0).length!==5||result[4].rows.filter(r=>r[5]!==0).length!==10) throw Error("coefficient summary");
console.log(result);
```
