# Fault-tolerant reads of the fully active thirteen-site wheel

The [fully active 13-site wheel](https://github.com/eliottcassidy2000/math/blob/4ee96cd5e9886d308f810d3be8ab81f0cfb11b5f/research/euclid-gilbreath-two-active-primes-cross-wheel-cutoff.md) leaves four possible literal binary depth-three words:
```
0011010101   0011010100   0010101100   1010101100
```
We query physical cells at depth three or later, with no cell reread. Since these words are binary, all later differences are literal XOR. Distinct cells with the same truth function are allowed. Announced erasures consume the cell; wrong answers are silent. The task is to identify the literal word, not the prime root or the full tape.

| Faults | Earliest feasible last depth | Adaptive at earliest depth | Fixed at earliest depth | Adaptive with all rows | Fixed with all rows |
|---|---:|---:|---:|---:|---:|
| None | 3 | 2 | 3 | 2 | 2 |
| One erasure | 4 | 3 | 6 | 3 | 4 |
| One wrong answer | 5 | 5 | 9 | 5 | 6 |
| One wrong answer and one erasure | 6 | 6 | 10 | 6 | 8 |
| Two wrong answers | 7 | 8 | 11 | 8 | 10 |

For one wrong answer, at the earliest feasible depth only three distinct nontrivial cuts exist, and each of the two within-pair cuts and the between-pair cut must appear three times in a fixed bank. Feedback uses only five physical reports. The last nonconstant depth, 12, exposes a new balanced partition (mask 6 below); this is why two fixed error-free reports become possible. The apex at depth 13 is constant on these four words.

## Exact verification

For a fixed bank, every pair needs Hamming distance at least twice the number of errors plus the number of erasures plus one. Enumerate counts of each available truth mask up to its physical multiplicity. For feedback, retain disjoint target sets by the number of wrong answers used so far. A yes/no branch either keeps a target's error count or increases it by one, and an erasure only removes a cell and consumes the erasure allowance. The recurrence exhausts choices and starts with all four targets at error count zero. The pruning bound first erases the remaining erased reports, then counts the distinct binary transcripts still needed by every target, with all permitted wrong-answer patterns. Constant readings can be ignored, since they provide no guaranteed information and cost an extra attempt.

```js
const W=["0011010101","0011010100","0010101100","1010101100"];
const R=W.map(w=>{
  let a=[Array.from(w,Number)];
  while(a.at(-1).length>1)a.push(a.at(-1).slice(1).map((x,i)=>x^a.at(-1)[i]));
  return a;
});
let M=[];
for(let d=0;d<=10;d++)for(let i=0;i<11-d-1;i++){
  let m=R.reduce((s,r,j)=>s+(r[d][i]<<j),0);
  m=Math.min(m,15^m);if(m)M.push([d+3,i+1,m]);
}
const solve=(D,E,S)=>{let menu=M.filter(x=>x[0]<=D),forms=[...new Set(menu.map(x=>x[2]))],C=forms.map(m=>menu.filter(x=>x[2]==m).length);
const pop=x=>x?1+pop(x&(x-1)):0,comb=(a,b)=>b===0?1:a<b?0:comb(a-1,b-1)*a/b;
let fixed=null;function sub(i,c,q){if(i===forms.length){if(q===0){for(let j=0;j<4;j++)for(let k=0;k<j;k++)if(c.reduce((a,v,l)=>a+v*((forms[l]>>j^forms[l]>>k)&1),0)<2*E+S+1)return;fixed=c;}return;}for(let t=0;t<=Math.min(C[i],q)&&!fixed;t++)sub(i+1,[...c,t],q-t);}
for(let q=1;q<13&&!fixed;q++)sub(0,[],q);
let witness=null;for(let t=1;t<=12;t++){const memo=new Map();function go(st,c,t,s){const U=st.reduce((a,b)=>a|b,0);if(pop(U)<=1)return 0;if(t===0)return null;let wt=0,T=t-s;if(T<0)return null;for(let j=0;j<st.length;j++){let sum=0;for(let i=0;i<=E-j;i++)sum+=comb(T,i);wt+=pop(st[j])*sum;}if(wt>2**T)return null;const key=[st,c,t,s].join("/");if(memo.has(key))return memo.get(key);for(let j=0;j<c.length;j++)if(c[j]){
const n=[...c];n[j]--;const m=forms[j];let yes=[],no=[];for(let k=0;k<=E;k++){yes[k]=(st[k]&m)|((st[k-1]??0)&(15^m));no[k]=(st[k]&(15^m))|((st[k-1]??0)&m);}const a=go(yes,n,t-1,s);if(a===null)continue;const b=go(no,n,t-1,s);if(b===null)continue;const d=s?go(st,n,t-1,s-1):0;if(d===null)continue;const o=[m,a,b,d];memo.set(key,o);return o;}memo.set(key,null);return null;}let o=go([15,...Array(E).fill(0)],C,t,S);if(o!==null){witness=[t,o[0]];break;}}
return {fixed:fixed?.reduce((a,b)=>a+b,0),bank:fixed?.map((v,i)=>[forms[i],v]).filter(x=>x[1]),adaptive:witness};};
for(const [E,S,D,a,f,A,F] of [[0,0,3,2,3,2,2],[0,1,4,3,6,3,4],
 [1,0,5,5,9,5,6],[1,1,6,6,10,6,8],[2,0,7,8,11,8,10]]){
 const p=solve(D,E,S),q=solve(13,E,S);
 if(p.adaptive?.[0]!==a||p.fixed!==f||q.adaptive?.[0]!==A||q.fixed!==F||
    (D>3&&solve(D-1,E,S).adaptive))throw Error("budget");
}
```

This concerns the finite wheel language. It does not assume all four words have been realized by actual consecutive primes.
