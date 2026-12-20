# Adaptive pooled XOR separates the six-mask and four-mask Brier registers

**Proved lower bound, finite-exact upper bound for the six-mask register.** For the six joint-erasure masks of the 19-guard family, adaptive XORs of phase memberships cost exactly **3t+e+3** for (0\le t\le8), with (t) silent errors and (e) announced erasures. The same expression is a lower bound for every (t). For the four masks of the mobile 18-guard family, the adaptive pooled optimum is **3t+e+2 for all t,e**. The instrument allows the same XOR to be queried again.

Start from [Fermat's physical-read and fixed-XOR bounds](https://github.com/eliottcassidy2000/math/blob/c23a51c8f0e2bba6c7ba618dcb74c90819cb357a/research/fermat-brier240-six-masks-adaptive-mixed-faults.md). Phase memberships reveal either a constant or one of the native coordinates (possibly complemented). The six words are (b,x,y) with xy=0, so all nonzero linear forms are available as pooled questions; a known complement changes no budget. For four masks there are two independent bits. These are readouts of a selected mask, not methods of building one.

## An unrestricted-question adversary

Three initially clean possibilities require at least 3t+2 binary questions even if every possible subset question is allowed. While all three are viable, answer with the majority, so at most one candidate's remaining lie allowance falls by one. Keep counting allowances until the first candidate is eliminated. If that has taken h questions, the two surviving allowances a,b satisfy h≥3t−a−b+1. Two candidates with allowances a,b need a+b+1 more questions: until then adversarial replies on separating queries can be divided between the two allowances. If the strategy tries to stop while all three survive it has not identified the mask. In the six-mask game, the first answer can leave at least three candidates with their budgets untouched. Add that first question to get 3t+3. For four masks the three-candidate argument already matches the adaptive physical upper bound. The erasure parameter adds exactly e: erase the first e questions for the lower bound; retry each erased query for the upper bound.

## Replay for six masks

Keep the number of disagreements for each candidate, capped at t+1. At each node choose one of seven nonzero linear forms, requiring both answer branches to solve within the remaining horizon. The binomial volume bound is necessary even adaptively: a fixed candidate and a distinct set of future lie positions produce distinct answer transcripts in a padded decision tree. Canonicalize the state only by permutations that preserve the question menu up to complements. The replay constructs both-branch winning states at horizons 3,6,9,12,15,18,21,24,27. At t=2 this saves one read over ten fixed pooled XORs and two over eleven adaptive physical reads. The all-t upper bound for six is not implied by this finite check.

```js
const play=(S,t,max)=>{const U=1<<Math.ceil(Math.log2(Math.max(...S)+1)),q=Array.from({length:U-1},(_,i)=>S.map(x=>{let a=x&(i+1);return (a^(a>>1)^(a>>2))&1;}));const C=Array.from({length:max+1},(_,n)=>Array.from({length:t+1},(_,k)=>{let s=1,c=1;for(let j=1;j<=k&&j<=n;j++){c=c*(n-j+1)/j;s+=c;}return s;}));const ps=[];function perm(P=[]){if(P.length<S.length){for(let i=0;i<S.length;i++)if(!P.includes(i))perm([...P,i]);return;}if(q.every(x=>q.some(y=>P.every((z,j)=>y[j]===x[z])||P.every((z,j)=>y[j]!==x[z]))))ps.push(P);}
perm();const mem=new Map(),B=t+2;let calls=0;
function go(a,h){calls++;if(a.filter(x=>x<=t).length<=1)return true;if(h===0||a.reduce((s,x)=>s+(x<=t?C[h][t-x]:0),0)>2**h)return false;
 let can=Infinity;for(const P of ps){let z=0;for(const j of P)z=z*B+a[j];can=Math.min(can,z);}let key=h+"|"+can;if(mem.has(key))return mem.get(key);
 for(const x of q){let b=a.map((v,i)=>Math.min(t+1,v+x[i])),c=a.map((v,i)=>Math.min(t+1,v+1-x[i]));if(go(b,h-1)&&go(c,h-1)){mem.set(key,true);return true;}}mem.set(key,false);return false;}
 let a=Array(S.length).fill(0);for(let h=0;h<=max;h++)if(go(a,h))return {t,h,calls,group:ps.length};return {t,h:null,calls,group:ps.length};};
for(let t=0;t<=8;t++)if(play([0,1,2,3,4,5],t,3*t+3).h!==3*t+3)throw Error("six masks");
```
