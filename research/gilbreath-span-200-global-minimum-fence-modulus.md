# The span-200 tape has globally minimal fence modulus 71#

[Euler's prime-count bound](https://github.com/eliottcassidy2000/math/blob/5408f18637f4b4246f924f12072f32dce30aa81d/research/euler-gilbreath-four-fences-prime-count-separation.md) reduces every possible cheaper fence to two cardinalities. Both are now excluded. For the eleven protected offsets
```
0,14,32,56,84,114,144,146,176,182,200
```
the globally minimum composite-fence modulus, with **no cutoff on its prime factors**, is
```
71# = 557940830126698960967415390.
```
The [explicit 71-smooth progression](https://github.com/eliottcassidy2000/math/blob/caeec81b03fe5eae27fd1fb43f1e2a06c49c20e6/research/euler-gilbreath-span-200-smaller-composite-fence.md) attains it. This is a modulus optimum for guaranteed compositeness of intervening offsets, not an actual consecutive-prime occurrence.

## First close the 18-factor case without a cost budget

Choose at most one admissible offset residue at each prime; the chosen residue may not hit a protected offset. Branch in increasing prime order, including the omit choice. Given the remaining unprotected positions U and a remaining number b of primes, calculate the maximum possible number of uncovered positions in each available prime row. Use the b largest such capacities, counting capacity one for any additional prime beyond the span. If even their sum is below |U| then no completion is possible, independent of product and of overlaps.

With b=18 at the root this cuts off the entire search by prime 43. In order, the numbers of surviving states before processing each prime and after processing 43 are
```
1,2,3,1,2,3,4,6,9,5,13,19,11,4,0.
```
Thus every fence needs at least 19 distinct primes. This bound is global, not just a bound within a smooth modulus. Since the product of any 20 distinct primes is at least 71#, a cheaper fence would now need exactly 19.

## Rule out a cheaper 19-factor choice

Run the same small-prime branches with exact product M tracked. At each state retain the uncovered coordinate set U, the remaining factor count b, and the admissible rows at unused primes. No used prime in a 19-factor fence can be redundant: removing it would contradict the 18-factor exclusion. In particular each remaining factor must cover at least one currently uncovered position, so |U|≥b, and its capacity must be nonzero.

Use three independent necessary tests:
1. The product of the b cheapest nonzero-capacity primes, multiplied by M, must be less than 71#.
2. The top b capacities must add to at least |U|.
3. Choose exactly b capacities in a 0/1 knapsack, forgetting their overlaps, and minimize the corresponding sum of integer costs floor(1000 log₂ p). That relaxed cost plus the costs already spent must be at most floor(1000 log₂(71#)). This implication is safe because the sum of floors is at most the floor of the product's logarithm. Compute each cost as the bit length of p^1000 minus one.

There is no arbitrary large-prime cutoff: any prime >200 covers a single position, and every unprotected offset may be covered by any such prime without hitting protected ones. Therefore one can replace the primes >200 of a candidate by the first that many primes >200 without increasing its product. At a search state at most b such factors could be used. The entire replay returns after 226,722 visits; no state passes the necessary tests as far as the branch at prime 67. Integer costs are only used to rule out branches; the actual comparison with the incumbent product uses BigInt.

The search also covers eventual composite guarantees by an arbitrary progression: if some unprotected offset is coprime to the modulus, Dirichlet gives infinitely many prime values in that shifted progression. If a protected offset is not coprime it cannot furnish large prime values at all. Thus the finite row-cover formulation is necessary, not merely a sufficient recipe; extra powers in the modulus do not help.

## Standalone replay

```js
function cut(D,limit=18){
 const V=[0,14,32,56,84,114,144,146,176,182,200],U0=Array.from({length:201},(_,i)=>i).filter(x=>!V.includes(x)),P=[];
 for(let p=2;p<=200;p++)if(!P.some(q=>p%q===0))P.push(p);
 let allowed=P.map(p=>{let v=Array(p).fill(1);for(let x of V)v[x%p]=0;return v;});
 let k=P.findIndex(p=>p>D),counts=Array(k+1).fill(0),leaves=[];
 function fit(i,U,b){
   if(U.length<=b)return true;
   let cap=new Int32Array(U.length+1);
   for(let j=i;j<P.length;j++){
    let z=new Int32Array(P[j]),m=0;
    for(let t of U){let r=t%P[j];if(allowed[j][r])m=Math.max(m,++z[r]);}
    cap[m]++;
   }
   let n=U.length;for(let c=cap.length-1;c>=2&&b>0;c--){let a=Math.min(b,cap[c]);b-=a;n-=c*a;if(n<=0)return true;}
   return n<=b;
 }
 function run(i,U,W,b){
   if(!fit(i,U,b))return;
   counts[i]++;
   if(i===k){leaves.push([U,W,b]);return;}
   run(i+1,U,[...W,-1],b);
   if(b<1)return;
   for(let r=0;r<P[i];r++)if(allowed[i][r]){let Z=U.filter(t=>t%P[i]!==r);if(Z.length<U.length)run(i+1,Z,[...W,r],b-1);}
 }
 run(0,U0,[],limit);return {D,limit,counts,leaves};
}
const c=cut(43,18);
if(c.leaves.length||c.counts.join()!=="1,2,3,1,2,3,4,6,9,5,13,19,11,4,0")
 throw Error("18-factor certificate");
function prove(){
 const V=[0,14,32,56,84,114,144,146,176,182,200],U0=Array.from({length:201},(_,i)=>i).filter(x=>!V.includes(x)),P=[];
 let add=0;for(let p=2;add<19;p++)if(!P.some(q=>p%q===0)){P.push(p);if(p>200)add++;}
 const high=P.findIndex(p=>p>200),C=557940830126698960967415390n, budget=(C**1000n).toString(2).length-1;
 const cost=P.map(p=>(BigInt(p)**1000n).toString(2).length-1), primes=P.map(BigInt);
 const allowed=P.map(p=>{let v=Array(p).fill(1);for(let x of V)v[x%p]=0;return v;});
 const counts=Array(high+1).fill(0);let visits=0;
 function fit(i,U,b,M,ell){
   if(U.length<b||b<1)return false;
   let cap=[], hist=new Int32Array(U.length+1), prod=M, need=b;
   for(let j=i;j<Math.min(P.length,high+b);j++){
    let m=1;
    if(j<high){let z=new Int16Array(P[j]);m=0;for(let t of U){let r=t%P[j];if(allowed[j][r])m=Math.max(m,++z[r]);}}
    if(!m)continue;cap.push([m,cost[j]]); hist[m]++;if(need){prod*=primes[j];need--;}
   }
   if(need||prod>=C)return false;
   let n=U.length,f=b;for(let c=hist.length-1;c>=1&&f;c--){let a=Math.min(f,hist[c]);f-=a;n-=c*a;}
   if(n>0)return false;
   if(i<4||b>15)return true;
   n=U.length;
   const D=Array.from({length:b+1},()=>new Uint32Array(n+1).fill(1e8));D[0][0]=0;let seen=0;
   for(let [m,p]of cap){for(let v=Math.min(++seen,b);v>=1;v--)for(let a=0;a<=n;a++){let r=Math.min(n,a+m),z=D[v-1][a]+p;if(z<D[v][r])D[v][r]=z;}}
   return ell+D[b][n]<=budget;
 }
 function go(i,U,W,b,M,ell){
   visits++;
   if(!U.length){if(M<C)throw JSON.stringify({W,M:String(M),b});return;}
   if(i===high){
     if(U.length!==b)return;
     let prod=M;for(let j=0;j<b;j++)prod*=primes[high+j];if(prod<C)throw JSON.stringify({W,U,M:String(prod),b});return;
   }
   if(!fit(i,U,b,M,ell))return;
   counts[i]++;
   go(i+1,U,[...W,-1],b,M,ell);
   for(let r=0;r<P[i];r++)if(allowed[i][r]){
    let Z=U.filter(t=>t%P[i]!==r);if(Z.length<U.length)go(i+1,Z,[...W,r],b-1,M*primes[i],ell+cost[i]);
   }
 }
 go(0,U0,[],19,1n,0);return [visits,counts];
}
const [visits,counts]=prove();
if(visits!==226722||counts.slice(18).some(Boolean))
 throw Error([visits,counts]);
console.log({visits,counts});
```

Archive transfers: [the exact largest-prime certificate](https://github.com/eliottcassidy2000/math/blob/b7bf75e97a5e26da20b6954194070aa294624f87/research/gilbreath-span-200-sharp-largest-fence-prime.md) retains actual covered positions; [the modulus comparison of the four tapes](https://github.com/eliottcassidy2000/math/blob/031afc3fb85797cdd425e6c62a2fb69c0212bd05/research/gilbreath-span-200-cheapest-among-four-score-six-tapes.md) supplies the safe integer knapsack relaxation; [the marked atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) distinguishes a prime-count obstruction from choosing the cheapest feasible factors. The local fence does not settle Gilbreath's conjecture or the actual prime adjacency of the tape.
