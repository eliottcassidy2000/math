# Exact noisy secant budget for two and three sites

The [direct-sum bounds](https://github.com/eliottcassidy2000/math/blob/ea96b9e3a207614f0ccd0a07bec0e7d090379fd3/research/gauss-gilbreath-repeatable-five-way-honest-and-fault-budgets.md) place the worst-case adaptive read budget for N five-way sites between 3N+1 and 3N+2. Queries must be distinct physical secants, each within a single site, with one wrong interval report in total. Exact decision recursion establishes the larger bound for **N=1,2,3**: the exact budgets are **5,8,11**. The model is independent secant report errors, not shared endpoint faults.

After a transcript, keep at each site two disjoint masks Z,O, representing words at mismatch counts zero and one from that site's reads. If all Z are nonempty, the global feasible set is the all-Z product together with the products having an O at exactly one site. If one Z is empty, the lie is forced there: every other site's O must be dropped before testing whether the tuple is determined. There can never be two empty Z masks simultaneously. On a matching mask M, update the queried site to (Z∩M,(Z minus M)∪(O∩M)). The extra branch M=0 represents an answer outside the listed values.

When all Z are nonempty, lower bound the remaining depth by the sum of the local truthful depths. This is valid because the local adversary can follow truthful answers and every candidate differing only at its site remains globally feasible; the argument does not require consecutive readout of the sites. With a forced lie, do not apply this pruning. Sort site states only for memoization, as site indices have no further significance. Every query uses one physical slot from its equality-partition class. The exact recursion rules out depths 4,7,10; the linked consecutive strategy gives the matching upper bounds. No general N≥4 assertion.

```js
function solve(N,B){
const Q=[[3,28],[27,4],[9,18,4],[3,4,24],[17,2,4,8],[9,22]], cap=[4,52,10,8,1,2],memo=new Map();let nodes=0, L=new Map(); function honest(z,o,c){if(pop(z|o)<=1)return 0;if(!z)return 0;const k=[z,o,...c].join();if(L.has(k))return L.get(k);let best=Infinity;for(let j=0;j<6;j++)if(c[j]){let t=0,d=c.slice();d[j]--;for(let m of Q[j])if(m&z)t=Math.max(t,1+honest(z&m,(z&~m)|(o&m),d));best=Math.min(best,t);}L.set(k,best);return best;}
const pop=x=>x.toString(2).replaceAll("0","").length;
const key=x=>x.join(",");
function dfs(A,b){const mandatory=A.findIndex(([z])=>!z);if(mandatory>=0)A=A.map(([z,o,...c],i)=>[z,i===mandatory?o:0,...c]);if(A.every(([z,o])=>pop(z|o)<=1))return true;if(!b)return false;
 if(A.every(([z])=>z)&&A.reduce((s,[z,o,...c])=>s+honest(z,o,c),0)>b)return false;
 const k=b+":"+A.map(key).sort().join(";");if(memo.has(k))return memo.get(k);
 nodes++;
 for(let i=0;i<A.length;i++){
  const [z,o,...c]=A[i];if(pop(z|o)<=1||i&&key(A[i])===key(A[i-1]))continue;
  for(let j=0;j<6;j++)if(c[j]){
   const d=c.slice();d[j]--;let yes=true;for(let m of [...Q[j],0]){
    let u=z&m,v=(z&~m)|(o&m);
    if(!(u|v)||!u&&A.some(([a],t)=>t!==i&&!a))continue;
    const Z=A.slice();Z[i]=[u,v,...d];
    if(!dfs(Z,b-1)){yes=false;break;}
   }
   if(yes){memo.set(k,true);return true;}
  }
 }
 memo.set(k,false);return false;}
 const a=Array.from({length:N},()=>[31,0,...cap]);return [dfs(a,B),nodes];
}
for(let N=1;N<=3;N++)if(solve(N,3*N+1)[0])throw Error("lower "+N);
```
