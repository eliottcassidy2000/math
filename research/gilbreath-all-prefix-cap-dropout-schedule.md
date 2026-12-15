# All prefix cap-dropout times in a single run pass

The [linear extractor](https://github.com/eliottcassidy2000/math/blob/0cdecce8cb61b6c24f86459088429ae46af7faad/research/gilbreath-linear-top-drop-and-sparse-cap-eight-handoff.md) computes when the top height H disappears from a supplied capped row. For *all prefixes of the same row* at once, there is a deterministic O(n log n)-time, O(n)-space computation, rather than invoking that O(n) routine independently on each prefix.

Split into maximal 0/H runs and normalize each by H. In a run, compute the left Pascal diagonal q by the ordinary in-place subset transform: q[j] is the XOR of the seed bits at submasks of j. For a prefix of this run of length l, the corresponding transform is exactly q[0:l]; no later seed coordinate participates at those indices. By maximum-height rigidity every H survives inside a single pure run; by the left-diagonal identity in the linked note, the deepest descendant H in a truncated run occurs at its last nonzero q[j]. Thus scan prefixes once with the maximum j over fully read runs and the read portion of the current run; initialize it at −1. The dropout depth in that prefix is one plus the running maximum. A mixed-height entry contributes no change. Truncating the last run introduces no exceptional source. This prepares a handoff schedule for nested finite approximations without falsely identifying it with a uniform infinite-wall cap.

Replay checks 659,180 prefix outputs for cap four against literal branching differences, exhaustively through length seven. Rows with no H start at dropout zero and the empty row is allowed as the final sentinel.

~~~js
function D(x){return x.slice(1).map((v,i)=>Math.abs(v-x[i]));}
function algo(x,H){let a=0,best=-1,out=[];
for(let i=0;i<x.length;){
 if(x[i]!==0&&x[i]!==H){out.push(best+1);i++;continue;}
 let j=i;while(j<x.length&&(x[j]===0||x[j]===H))j++;
 let b=x.slice(i,j).map(v=>v/H);
 for(let k=1;k<b.length;k*=2)for(let m=0;m<b.length;m++)if(m&k)b[m]^=b[m^k];
 for(let v=0;v<b.length;v++){if(b[v])best=Math.max(best,v);out.push(best+1);}
 i=j;
}return out;}
let count=0;for(let n=1;n<=7;n++)for(let m=0;m<5**n;m++){let a=Array.from({length:n},(_,i)=>Math.floor(m/5**i)%5),r=algo(a,4);
for(let j=1;j<=n;j++){let b=a.slice(0,j),d=0;while(b.includes(4)){b=D(b);d++;}if(d!==r[j-1])throw Error(JSON.stringify({a,j,d,r}));count++;}}
console.log({count});
~~~
