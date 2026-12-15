# One exact 0/4 mark certifies the full 248-gap staggered guard

For the actual depth-172 slice around prime 191,913,031, use exactly the supplied alternatives in the [fifteen-mark screen](https://github.com/eliottcassidy2000/each-problem/blob/971a504dbd5ff7f9a1aab3cc209507b48bb026aa/gilbreath/248-gap-satellite-exact-one-mark-and-fifteen-mark-screen.md): offsets −80 through +180, with every 0/4 cell free to take either height and all other cells exact. For the [143-cell three-plateau guard](https://github.com/eliottcassidy2000/math/blob/da58da3083c887ec1db6e246787c15f4b3e8a617/research/gilbreath_two_sided_cap_guard_exact_plateau_budget_20261215.md), including its shallow baseline tests in this slice, **exactly one supplied 0/4 mark is necessary and sufficient: +98 must be 4**. With the mark unknown the only possibly bad tested cells are at ending offset +98 and absolute depths 173 and 174, both of height 6 when that mark is 0. Every other tested cell is at most 4 under every one of the 2^116 assignments.

The Cartesian screen's 15 labels, and its hybrid reduction to 13, preserve arbitrary independent choices of the two parents and thereby discard shared-input correlations. Here a reduced ordered multi-terminal binary decision diagram (MTBDD) stores every cell as an exact function of the shared source switches. State labels are the actual depth-172 ending offsets, not fresh choices at each daughter. Form each difference by ascending the least unresolved common offset in its two diagrams; if only one diagram depends on it, the other is carried unchanged to both branches. At terminals take the absolute difference. Coalesce identical nodes and collapse identical branches. By induction this computes exact functions on all allowed assignments. The maximum leaf gives the verdict without sampling, independent-parent approximation, or assuming any additional prime arithmetic. The census uses 483 nonterminal nodes in the unpinned model.

This is the same 143 guard-cell geometry, not a savings in the cost of computing depth-172 inputs from primes, nor a check outside the specified strip. It also assumes exact non-0/4 heights as in the original model. It is not an infinite wall certificate.

## Standalone exact replay (Node.js)

~~~js
const low=191904000,high=191919001,s=new Uint8Array(high-low+1),small=[];
for(let q=2;q*q<=high;q++)if(!small.some(p=>q%p===0)){
 small.push(q);
 for(let j=Math.max(q*q,Math.ceil(low/q)*q);j<=high;j+=q)s[j-low]=1;
}
const p=[];for(let j=low;j<=high;j++)if(!s[j-low])p.push(j);
const k=p.indexOf(191913031),L=-80,U=180;
if(p[k-1]!==191912783)throw Error('anchor');
let Y=p.slice(k+L-172,k+U+1);
for(let d=0;d<172;d++)Y=Y.slice(1).map((v,i)=>Math.abs(v-Y[i]));
if(Math.max(...Y)>=128||Y.filter(v=>v===0||v===4).length!==116)throw Error('slice');
function g(j){return j>=0&&j<=65?63:j>=96&&j<=97?3:j>=104&&j<=108?4:0;}
const G=Array.from({length:64},()=>[]);
let cost=0;
for(let j=L+1;j<=U;j++)for(let d=g(j);d<=Math.max(g(j),g(j-1));d++){
 G[d].push(j);
 if(d)cost++;
}
if(cost!==143)throw Error('geometry');
function run(pin){
 const N=Array.from({length:128},(_,i)=>[Infinity,i,i]),keys=new Map,cache=new Map,top=new Map;
 function node(v,l,h){
  if(l===h)return l;
  const k=[v,l,h].join();if(keys.has(k))return keys.get(k);
  const id=N.length;N.push([v,l,h]);keys.set(k,id);return id;
 }
 function diff(a,b){
  if(a===b)return 0;
  if(a<128&&b<128)return Math.abs(a-b);
  if(a>b)[a,b]=[b,a];const k=[a,b].join();
  if(cache.has(k))return cache.get(k);
  const [v,l,h]=N[a],[w,m,n]=N[b],t=Math.min(v,w);
  const z=node(t,diff(v===t?l:a,w===t?m:b),diff(v===t?h:a,w===t?n:b));
  cache.set(k,z);return z;
 }
 function mx(z){
  if(z<128)return z;
  if(!top.has(z))top.set(z,Math.max(mx(N[z][1]),mx(N[z][2])));
  return top.get(z);
 }
 const x=Y.map((v,i)=>i+L===98&&pin>=0?pin:v===0||v===4?node(i,0,4):v),bad=[];
 for(let d=0;d<=63;d++){
  for(const j of G[d]){const m=mx(x[j-L]);if(m>4)bad.push([j,d,m]);}
  if(d<63)for(let j=x.length-1;j>d;j--)x[j]=diff(x[j],x[j-1]);
 }
 return [bad,N.length-128];
}
const r=[-1,0,4].map(run);
if(JSON.stringify(r)!=='[[[[98,1,6],[98,2,6]],483],[[[98,1,6],[98,2,6]],479],[[],479]]')throw Error(JSON.stringify(r));
~~~
