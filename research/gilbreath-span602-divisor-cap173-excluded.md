# The span-602 cubic packet cannot be covered at divisor cap 173

The minimum cap of a single CRT progression that forces all nonendpoints of the strict span-602 packet to be composite is now in **{179,181,191}**. [The earlier bracket](https://github.com/eliottcassidy2000/math/blob/0761a11f01315d084c02a2b51361e2366c152c3b/research/gilbreath-three-sign-cubic-packet-divisor-cap-bracket.md) excluded caps through 167 and supplied a 191-cover. The exclusion here searches all phases, not only those keeping [the fixed small-prime prefix](https://github.com/eliottcassidy2000/math/blob/fbea33ac7b3d3ecdb06fcbb33a3f303c3b1e3c8f/research/gilbreath-span602-frozen-prefix-67-exact-cap-191.md).

For odd start a, the odd positions are a+2x. The nine required endpoint offsets in x are 0,4,9,16,28,49,88,165,301. Every odd prime p supplies exactly one x-residue, and it must avoid all endpoints. Each remaining prime can clear at most the largest uncovered count in one of its legal classes. If the sum of these maxima is less than the number of outstanding offsets, completion is impossible. If it is not, the next chosen class still has to cover at least the outstanding count minus the sum of all *other* maxima. Distinct classes with the same intersection with the uncovered set are interchangeable. This exhausts all legal choices.

The replay updates phase cardinalities by removing only the newly covered points, and obtains each prime's current maximum from its histogram of legal phase sizes. This is exact integer bookkeeping, not a sieve heuristic. The search at 173 returns false after 256,082 visited states. A completion with still smaller cap could always be extended to 173 by including an arbitrary additional legal class, so all smaller caps also fail. This only concerns compositeness forcing; it neither excludes the strict tape among actual consecutive primes nor proves Gilbreath.

```js
function check(cap) {
 const E = [0,4,9,16,28,49,88,165,301];
 const X = Array.from({length:300}, (_,j)=>j+1).filter(x=>!E.includes(x)), P=[];
 for(let p=3;p<=cap;p+=2) if(P.every(q=>q*q>p||p%q)) P.push(p);
 const B=P.map(p=>Array.from({length:p},(_,r)=>E.some(x=>x%p===r)?null:X.filter(x=>x%p===r)));
 const counts=B.map(a=>Int16Array.from(a,b=>b?b.length:-1));
 const levels=counts.map(a=>{const b=new Int16Array(302);for(const v of a)if(v>=0)b[v]++;return b});
 const max=counts.map(a=>Math.max(...a)), live=new Uint8Array(302);
 const rem=P.map(p=>Uint8Array.from({length:302},(_,x)=>x%p));
 for(const x of X)live[x]=1;
 function move(i,x,d){
  live[x]+=d;
  for(let j=i+1;j<P.length;j++){
   const k=rem[j][x], c=counts[j][k];if(c<0)continue;
   levels[j][c]--;levels[j][c+d]++;counts[j][k]+=d;
   if(c+d>max[j])max[j]=c+d;
   else if(!levels[j][max[j]])max[j]--;
  }
 }
 let nodes=0;
 function visit(i,m){
  nodes++;
  if(!m) return true;
  if(i===P.length) return false;
  let s=0;for(let j=i;j<P.length;j++)s+=max[j];
  if(s<m) return false;
  const groups=Array.from({length:max[i]+1},()=>new Map());
  for(let r=0;r<P[i];r++){
   const k=counts[i][r];if(k<0||k<m-(s-max[i]))continue;
   const q=B[i][r].filter(x=>live[x]);groups[k].set(q.join(),q);
  }
  for(let k=max[i];k>=0;k--)for(const q of groups[k].values()){
   for(const x of q)move(i,x,-1);
   if(visit(i+1,m-k)) return true;
   for(const x of q)move(i,x,1);
  }
  return false;
 }
 const found=visit(0,X.length);
 return [found,nodes];
}
if (check(173).join() !== "false,256082") throw Error("cap-173 replay");
console.log("verified");
```
