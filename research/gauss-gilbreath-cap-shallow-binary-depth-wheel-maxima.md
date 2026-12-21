# Bounded prime packets entering the binary regime below row one

[Neményi’s finite wheel gate](https://github.com/eliottcassidy2000/math/blob/78e2f756bb3a18a8befd2b1062e0cbcf3b4ca508/research/nemenyi-gilbreath-capped-shallow-entry-prime-wheel-gates.md) and [Hardy’s sharp all-wheel witnesses](https://github.com/eliottcassidy2000/math/blob/6d07b61e49bb6f1df78486e730eb87ce044ff28a/research/hardy-gilbreath-shallow-caps4-5-all-wheels-sharp.md) work at depth one. Keeping the actual right-edge suffix, rather than just the last gap, transfers the finite state to any prescribed depth. Here a cap is on the positive raw half-gaps within a local packet.

| First required binary row | Half-gap cap | Exact all-wheel maximum | Wheel proving upper bound | Prime-start-to-end span of admissible witness |
|---:|---:|---:|---:|---:|
| 2 | 3 | 12 | through 11 | 48 |
| 2 | 4 | 38 | through 19 | 188 |
| 2 | 5 | 38 | through 19 | 198 |
| 3 | 3 | 13 | through 11 | 50 |
| 4 | 3 | 18 | through 11 | 76 |

The extremizers pass every prime separately, not just the displayed wheel. In particular at cap 3 the all-wheel maxima are 6, 12, 13, 18 at depths 1, 2, 3, 4. Even **without requiring any binary row**, cap 3 cannot exceed 18 after excluding primes in the wheel through 13. To see this, the consecutive survivors of that wheel split into stretches at every gap larger than the cap. Skipping allowed survivors cannot cross a barrier, and cannot increase a stretch's length. The period census in the replay gives maximum 18, which the row-four word already attains.

In the actual scan from 23 through 34,136,077, the row-two maxima at caps 3,4,5 are 9,14,15, with witnesses 113143→113177, 53→113, and 673→773. For comparison, at row one the same scan has maxima 11 at both caps 6 and 7 (witness 55787→55849). All records refer to the longest block wholly inside that scan.

## Method

After receiving a gap g, the retained suffix is updated by b₀=g and bⱼ=|aⱼ₋₁−bⱼ₋₁|, where a is the old suffix. Retain b₀,…,b_(d−1) and reject only when the newly exposed row-d entry exceeds one. A state is this bounded suffix together with the current endpoint residue. Thus the automaton has at most Q B^d states, far fewer than keeping the whole triangle. Before d raw gaps have arrived, initialize by all shorter feasible prefixes. The longest-path recursion checks for reachable cycles; on these instances it finds none. To check all-wheel admissibility of a witness, test just primes at most its number of vertices. The states concern survival, not adjacency. A CRT cover and the prime-tuples conjecture would realize each admissible word as consecutive primes, but the conjecture is not used for the upper bounds.

This quantifies how the cap mechanism weakens with a moving binary entry. It is a local obstruction, not a bound proving Gilbreath.

## Replay

```js
function suffixWheel(primes,B,D){
 const Q=primes.reduce((a,b)=>a*b,1),S=B**D;const valid=new Uint8Array(Q).fill(1);for(const p of primes)for(let j=0;j<Q;j+=p)valid[j]=0;
 const F=Array.from({length:S},()=>new Int16Array(B+1).fill(-1)), digits=y=>Array.from({length:D},(_,i)=>Math.floor(y/B**i)%B), enc=a=>a.reduce((s,v,i)=>s+v*B**i,0);
 for(let y=0;y<S;y++){const a=digits(y);a[0]++;for(let g=1;g<=B;g++){const b=[g];for(let i=1;i<=D;i++)b.push(Math.abs(b[i-1]-a[i-1]));if(b[D]<=1){b.pop();b[0]--;F[y][g]=enc(b);}}}
 const mem=new Int16Array(Q*S);let best=0,w=null;
 function dfs(r,y){const k=r*S+y;if(mem[k]===-1)throw Error("cycle");if(mem[k])return mem[k]-1;mem[k]=-1;let m=0;for(let g=1;g<=B;g++){const t=(r+2*g)%Q,z=F[y][g];if(z>=0&&valid[t])m=Math.max(m,1+dfs(t,z));}mem[k]=m+1;return m;}
 function begin(start,r,a,gaps){if(gaps.length===D){const b=a.slice();b[0]--;const y=enc(b),h=D+dfs(r,y);if(h>best){best=h;w={r,y,gaps};}return;}
 for(let g=1;g<=B;g++){const t=(r+2*g)%Q;if(!valid[t])continue;const b=[g];for(let i=1;i<=a.length;i++)b.push(Math.abs(a[i-1]-b[i-1]));begin(start,t,b,[...gaps,g]);}}
 for(let r=0;r<Q;r++)if(valid[r])begin(r,r,[],[]);
 const g=w.gaps.slice();let {r,y}=w;while(g.length<best){for(let h=1;h<=B;h++){const t=(r+2*h)%Q,z=F[y][h];if(z>=0&&valid[t]&&dfs(t,z)===best-g.length-1){g.push(h);r=t;y=z;break;}}}
 const off=[0];for(const h of g)off.push(off.at(-1)+2*h);const bad=[];for(let p=2;p<=off.length;p++){let prime=true;for(let q=2;q*q<=p;q++)if(!(p%q))prime=false;if(prime&&new Set(off.map(x=>x%p)).size===p)bad.push(p);}
 return {B,D,primes,best,g,bad,span:off.at(-1)};
}
const cases=[[[3,5,7,11],3,2,12,48],[[3,5,7,11,13,17,19],4,2,38,188],[[3,5,7,11,13,17,19],5,2,38,198],[[3,5,7,11],3,3,13,50],[[3,5,7,11],3,4,18,76]];
for(const [P,B,D,expected,span] of cases){
 const a=suffixWheel(P,B,D);
 if(a.best!==expected||a.span!==span||a.bad.length)throw Error(JSON.stringify(a));
 console.log(a.B,a.D,a.best,a.g);
}
const Q=15015,V=[];for(let i=0;i<Q;i++)if([3,5,7,11,13].every(p=>(2*i+1)%p))V.push(i);
V.push(...V.slice().map(x=>x+Q));let run=0,M=0;
for(let i=1;i<V.length;i++){run=V[i]-V[i-1]<=3?run+1:0;M=Math.max(M,run);}
if(M!==18)throw Error("unrestricted depth");
const limit=34_136_077,S=new Uint8Array(limit+1);
for(let p=2;p*p<=limit;p++)if(!S[p])for(let j=p*p;j<=limit;j+=p)S[j]=1;
const T=[[1,6],[1,7],[2,3],[2,4],[2,5]].map(([d,b])=>({d,b,run:0,best:0}));
let x=0,g1=0,g2=0,n=0;const R=[0,0,0];
for(let p=23;p<=limit;p+=2)if(!S[p]){
 if(x){const g=(p-x)/2;R[n%3]=x;
  for(const o of T){
   if(g>o.b)o.run=0;
   else if(o.run>=o.d&&(o.d===1?Math.abs(g-g1)>1:Math.abs(Math.abs(g-g1)-Math.abs(g1-g2))>1)){
     o.run=o.d;o.start=R[(n-o.d+1+3)%3];
   }else{if(!o.run)o.start=x;o.run++;}
   if(o.run>o.best){o.best=o.run;o.first=o.start;o.last=p;}
  }
  n++;g2=g1;g1=g;
 }
 x=p;
}
if(JSON.stringify(T.map(o=>[o.best,o.first,o.last]))!=="[[11,55787,55849],[11,55787,55849],[9,113143,113177],[14,53,113],[15,673,773]]")throw Error("actual prime scan");
```
