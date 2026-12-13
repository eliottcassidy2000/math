# A203069 at sixth order: 24 prime-query loss terms

Let H(Y) count unqueried odd primes through Y and U(Y) all unqueried odd sums from 3 through Y. Add the sextuple terms below to [Cauchy's fifth-order formula](https://github.com/eliottcassidy2000/math/blob/a6406f3d5af3a8f9cebcc761e1060a53a38d6499/research/cauchy_a203069_fifth_order_query_loss_20261213.md). The remainder in both is then O(Y/log^7 Y), unconditionally. Each ordered gap vector means count prime sextuples with those exact successive gaps, starting at most Y; no requirement that they be consecutive in the list of primes. The last two columns are the H and U coefficients.

```text
a b c d e   H  U
 2  4  2  4  6   0   1
 2  4  2  4  8  -2   1
 2  4  2 10  2  -1   0
 2  4  2 10  8   1  -1
 2  4  2 12  6  -1   1
 2  4  6  2  6  -1   1
 2  4  6  2 10   1  -1
 2  4  6  6  2  -1   0
 2  4  6  8  4   0   1
 2  4  6  8  6  -1   1
 2  4  8  6  4   0  -1
 2  4  8  6  6   1  -1
 4  2  4  2  4  -1   0
 4  2  4  2 10   0   1
 4  2  4  2 12  -1   1
 4  2  4  6  6   0   1
 4  2  4  6  8  -1   1
 4  2  4  8  6   1   0
 6  2  4  6  8  -1   1
 6  2  4  8  6   1   0
 6  4  2  4  2   1   0
 6  4  2  4  6  -1   0
 6  4  2  4  8   0  -1
 6  4  2  6  4   0  -1
```

The coefficient -2 is new at this order. For gaps (2,4,2,4,8), offsets are (0,2,6,8,12,20). The sums of raw H over subsets of sizes 1 through 6 are (0,3,8,7,4,0). Alternating gives -2, not the count of two hidden primes in the full six-set (in fact the full abstract six-set has H=0). The U sums (6,25,43,37,15,3) give +1.

## Proof of finite support and error

The cited fifth-order paper proves that any left component of up to four blockers has restarted by last/2+8 and has read no position above last+20 by that step. Here a normalized even position 0 denotes the first blocker at the synchronized frontier, and “restarted” means the previous output and both least-unused pointers are exactly those of the no-blocker track. For a five-set whose consecutive gaps are all at most 20, the identical reset and largest-query test passes for all 10^4 possibilities, with no congruence restriction. If a five-set has a larger gap, split at such a gap. The left part has at most four blockers, so restarts before the first right blocker, with no earlier query of a right site. The right starts on the natural track and has at most four blockers; it again obeys the bound relative to the final blocker. Reapply the same observation to any subset. Thus the 20 fence holds for arbitrary sets of up to five blockers.

If a six-set has a gap above 20, the two sides of every subset evolve independently and its defect vector adds across that cut. The mixed Boolean difference across six sites then vanishes (sum the alternating signs on the other nonempty side). Therefore there are only 10^5 gap patterns to inspect. The code computes the alternating sum of the raw defect pair over all nonempty subsets on each eligible pattern, with the empty contribution zero. Parity excludes prime 2 as an obstruction and the only other possible obstructing primes for six offsets are 3 and 5; any obstruction forces a bounded initial exception. The exact replay yields 24 eligible nonzero vectors.

Use the proven width-eight reset for the actual prime track and cluster at consecutive gaps ≤128, as in the fifth-order note. Sets of at most six are counted exactly by the Boolean transform. In a larger cluster each prime is in a consecutive seven-tuple of diameter ≤768. By the fixed-pattern [Selberg upper-bound sieve, Green–Tao (1.8)](https://www.numdam.org/article/JTNB_2006__18_1_147_0.pdf#page=5), each of the finitely many admissible seven-tuple types has O(Y/log^7 Y) occurrences. Every member affects only O(1) queries or motif instances by bounded displacement and fixed motif diameter. Initial and endpoint exceptions are handled exactly as at fifth order. This bounds the remainder; no infinitude of sextuples is inferred.

## Exact JavaScript replay

```js
const answer=(()=>{
function F(A) {
  const end = (A.at(-1)>>1)+8;
  const used = new Uint8Array(2*end+32), seen = new Uint8Array(4*end+64);
  const p=[0,1], B=new Set(A);
  let x=-1, last=0;
  for(let i=0;i<=end;i++) for(let y=p[i&1];;y+=2) {
    if(used[y]) continue;
    const s=x+y+1; seen[s]=1; last=Math.max(last,s);
    if(!B.has(s)) {
      used[y]=1; x=y;
      while(used[p[i&1]]) p[i&1]+=2;
      break;
    }
  }
  if(x!==end || p[0]+p[1]!==2*end+3 || last>A.at(-1)+20)
    throw Error("reset "+A);
  let h=0,u=0;
  for(const a of A) h+=!seen[a];
  for(let a=0;a<=2*end;a+=2) u+=!seen[a];
  return [h,u];
}


const data=[],saved=new Map();let checks=0,cases=0;
function sweep(a,n,cb){if(a.length===n){cb(a);return}for(let g=2;g<=20;g+=2)sweep([...a,a.at(-1)+g],n,cb);}
sweep([0],5,A=>{F(A);checks++;});
function val(A){const B=A.map(x=>x-A[0]),k=B.join();if(!saved.has(k))saved.set(k,F(B));return saved.get(k)}
sweep([0],6,A=>{
 cases++;if([3,5].some(p=>new Set(A.map(x=>x%p)).size===p))return;
 let h=0,u=0;
 for(let m=1;m<64;m++){
 const B=A.filter((_,i)=>(m>>i)&1),[x,y]=val(B),sg=B.length%2?-1:1;
 h+=sg*x;u+=sg*y;
 }
 if(h||u)data.push([...A.slice(1).map((x,i)=>x-A[i]),h,u]);
});
return {checks,cases,data};

})();
const expected=[[2,4,2,4,6,0,1],[2,4,2,4,8,-2,1],[2,4,2,10,2,-1,0],[2,4,2,10,8,1,-1],[2,4,2,12,6,-1,1],[2,4,6,2,6,-1,1],[2,4,6,2,10,1,-1],[2,4,6,6,2,-1,0],[2,4,6,8,4,0,1],[2,4,6,8,6,-1,1],[2,4,8,6,4,0,-1],[2,4,8,6,6,1,-1],[4,2,4,2,4,-1,0],[4,2,4,2,10,0,1],[4,2,4,2,12,-1,1],[4,2,4,6,6,0,1],[4,2,4,6,8,-1,1],[4,2,4,8,6,1,0],[6,2,4,6,8,-1,1],[6,2,4,8,6,1,0],[6,4,2,4,2,1,0],[6,4,2,4,6,-1,0],[6,4,2,4,8,0,-1],[6,4,2,6,4,0,-1]];
if(answer.checks!==10000||answer.cases!==100000||JSON.stringify(answer.data)!==JSON.stringify(expected))throw Error("table");
console.log(answer);
```
