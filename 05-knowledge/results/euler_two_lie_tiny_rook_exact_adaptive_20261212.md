# The missing thin-board two-lie cases

Complete [Shannon's two-lie thin-board result](https://github.com/eliottcassidy2000/math/commit/330d8be23a709c5dd19a49e28f1858ca85aaafe2). The unrestricted adaptive budgets on 2 by 2, 2 by 3 and 2 by 4 are respectively **11, 13, 15**. Together with Shannon's theorem, the answer for every 2 by n with n>=4 is 3n+3. The two smaller boards both cost strictly more than that same formula predicts.

The first two values use exact decision-tree recursion. A state stores three bitsets for the inputs that disagree with zero, one, or two past replies. Set the last cell to zero to quotient global complement. Each legal query divides every bitset: the disagreeing part moves up one lie level, and any input exceeding two lies disappears. A state is solvable in h steps exactly when it contains at most one input or at least one legal query has two solvable children in h-1 steps. The sphere pruning test counts continuations over padded depth h: the respective weights are 1+h+binom(h,2), 1+h, 1. Distinct inputs need disjoint answer strings. Sorting by larger child weight has no effect on completeness. Translating all candidate inputs by a fixed binary word just interchanges some reply labels and preserves solvability; this allows the displayed state normalization.

For 2 by 3, depth 12 rejects after 6006 normalized memo states, and depth 13 accepts. For 2 by 2, depth 10 rejects after 258 states and depth 11 accepts. For 2 by 4, Shannon's unrestricted lower bound is 15. Its upper is 12 initial reads (a square in each row and all four rungs) and at most 3 follow-ups by the same exact recursion on the surviving list. By XOR translation it suffices to check the 79 patterns with at most two errors from the zero board. The histogram of minimum follow-up counts at depths 0,1,2,3 is respectively 1,30,4,44. The prism on 2 by 3 has a depth-4 residual pattern, so its fixed-bank-plus-three approach cannot work either.

```js
function exact(n,q){
const N=2*n,V=1<<(N-1),ALL=V===32?-1:(1<<V)-1;
let Q=[];for(let i=0;i<N;i++)for(let j=i+1;j<N;j++)if((i<n)===(j<n)||i%n===j%n){let mask=0;for(let v=0;v<n2;v++)if(((v>>i)^(v>>j))&1)mask|=1<<v;Q.push({i,j,mask});}
function pc(x){x=x-((x>>>1)&0x55555555);x=(x&0x33333333)+((x>>>2)&0x33333333);return Math.imul((x+(x>>>4))&0x0f0f0f0f,0x01010101)>>>24;}
let memo=new Map(),calls=0;
let w=(a,b,c,h)=>pc(a)*(1+h+h*(h-1)/2)+pc(b)*(1+h)+pc(c);
function f(a,b,c,h){
 const all=a|b|c;if((all&(all-1))===0)return true;
 if(w(a,b,c,h)>1<<h || h===0)return false;
 if(a!==0){const v=31-Math.clz32(a&-a);let trans=x=>{let y=0;while(x){let z=x&-x;x^=z;y|=1<<((31-Math.clz32(z))^v);}return y;};if(v){a=trans(a);b=trans(b);c=trans(c);}}
 let key=[a,b,c,h].join(",");if(memo.has(key))return memo.get(key)>=0;calls++;
 let cand=Q.map(({mask:m},i)=>{let A=[a&~m,(b&~m)|(a&m),(c&~m)|(b&m)],B=[a&m,(b&m)|(a&~m),(c&m)|(b&~m)];
 return {i,A,B,s:Math.max(w(...A,h-1),w(...B,h-1))};}).sort((x,y)=>x.s-y.s);
 for(let {i,A,B,s} of cand){if(s>(1<<(h-1)))break;if(f(...A,h-1)&&f(...B,h-1)){memo.set(key,i);return true;}}
 memo.set(key,-1);return false;}
let pass=f(ALL,0,0,q);return {pass,calls,Q,keys:memo.size,root:memo.get([ALL,0,0,q].join(","))};}
function thin(n,B){
let N=2*n,Vs=1<<(N-1),Q=[]; const M=2;for(let i=0;i<N;i++)for(let j=i+1;j<N;j++)if((i<n)===(j<n)||i%n===j%n)Q.push([i,j]);
if(!B)B=Q.filter(([i,j])=>i%n===j%n || Math.min((i-j+n)%n,(j-i+n)%n)===1);
const x=(v,[i,j])=>((v>>i)^(v>>j))&1;
let memo=new Map();
function find(S,h){if(S.length<=1)return true;if(h===0)return false;const t=S.map(x=>x.join(':')).join(',')+'|'+h;if(memo.has(t))return memo.get(t);
let W=S.reduce((a,[v,r])=>a+1+(r>=1?h:0)+(r>=2?h*(h-1)/2:0),0);if(W>1<<h)return false;
for(const q of Q){let good=true;for(let b=0;b<2;b++){let R=[];for(let [v,k] of S){let z=k-(x(v,q)!==b);if(z>=0)R.push([v,z]);}
if(!find(R,h-1)){good=false;break;}}if(good){memo.set(t,true);return true;}}
memo.set(t,false);return false;}
let err=[0];for(let i=0;i<B.length;i++){err.push(1<<i);for(let j=0;j<i;j++)err.push((1<<i)|(1<<j));}
let hist={};for(let z of err){let S=[];for(let v=0;v<Vs;v++){let d=B.filter((q,i)=>x(v,q)!==((z>>i)&1)).length;if(d<=M)S.push([v,M-d]);}let h=0;while(!find(S,h))h++;hist[h]=(hist[h]||0)+1;}
return {B,hist};}
for (const [n,q] of [[2,10],[2,11],[3,12],[3,13]]) console.log(n,q,exact(n,q));
console.log(thin(4));
```
