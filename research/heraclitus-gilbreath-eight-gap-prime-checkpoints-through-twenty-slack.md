# Startup prime-only checkpoints through twenty units of span slack

[Neményi’s frontier through ten](https://github.com/eliottcassidy2000/math/blob/6c28df732c0e635122e8caff5526084526023199/research/nemenyi-gilbreath-startup-prime-checkpoint-slack-frontier.md) is extended here to twenty. Consider the same first 45 odd-prime prefixes as [the eight-gap startup span theorem](https://github.com/eliottcassidy2000/math/blob/3cab4f2bbae1d2435e204d6427bec0353951cd27/research/gilbreath-eight-gap-single-span-simplex-three-prime-wheel.md). All eight chosen future endpoints must themselves be prime; they need not be consecutive. Allow the last endpoint to exceed the observed eighth next prime by at most 2t. A fixed set of absolute prime checkpoints requires that every checkpoint strictly between the start and the chosen final endpoint must be selected. Count the least size of a single bank valid at all 45 prefixes.

For t=11,…,20 the exact optima and the numbers of minimum banks are:
```
t        11  12  13  14  15  16  17  18  19   20
size     13  13  13  13  14  15  15  15  15   16
banks   160  30  25  25  20 117  72  63  45 2406
```
At t=20 one minimum bank is 5,7,11,17,23,29,31,47,59,61,71,79,101,127,151,211. Thus ten more units of span slack cost only three additional checkpoints relative to t=10, but the set of optimal banks changes even across a plateau in the count.

The parser is a direct marked-endpoint computation. Each unsafe prime-only packet gives its exact skipped-prime set. A checkpoint bank is valid iff it hits each such set. Remove supersets and force all singleton constraints first. In the remaining search, branch on every element of the first uncovered set; every solution must take at least one. This counts all optimal banks (deduplicated by their bit masks), not just one witness.

## Replay
```js
const P=[];for(let p=3;p<=500;p+=2){let ok=true;for(let q=3;q*q<=p;q+=2)if(p%q===0){ok=false;break;}if(ok)P.push(p);}
const T=20,F=Array.from({length:T+1},()=>new Set),sizes=[],counts=[];let E=[];
for(let n=0;n<=44;n++){
 if(n){let g=(P[n]-P[n-1])/2,u=[g];for(const v of E){g=Math.abs(g-v);u.push(g);}E=u;}
 let m=n+8;while(P[m+1]<=P[n+8]+2*T)m++;
 const L=Array.from({length:9},(_,i)=>new Uint8Array(E.length+i));L[0].set(E);
 function step(d,i,chosen,bad){
  if(d===8){if(!bad)return;let e=i-1,exc=(P[e]-P[n+8])/2,z=((1n<<BigInt(e+1))-(1n<<BigInt(n+1)))^chosen;
   for(let t=exc;t<=T;t++)F[t].add(z);return;}
  for(let j=i;j<=m-(7-d);j++){
   let x=(P[j]-P[i-1])/2;L[d+1][0]=x;
   for(let k=0;k<L[d].length;k++){x=Math.abs(x-L[d][k]);L[d+1][k+1]=x;}
   step(d+1,j+1,chosen|(1n<<BigInt(j)),bad||x>1);
  }
 }
 step(0,n+1,0n,false);
}
const pc=x=>{let n=0;for(;x;x&=x-1n)n++;return n};
for(let t=0;t<=T;t++){
 const A=[];for(const z of [...F[t]].sort((a,b)=>pc(a)-pc(b)))if(!A.some(a=>(a&z)===a))A.push(z);
 const required=A.filter(x=>!(x&(x-1n))).reduce((s,x)=>s|x,0n);
 let best=100,w=new Set;
 function dfs(s){const n=pc(s);if(n>best)return;const z=A.find(x=>!(x&s));
  if(z===undefined){if(n<best){best=n;w=new Set;}w.add(s);return;}
  for(let m=z;m;m&=m-1n)dfs(s|(m&-m));}
 dfs(required);sizes.push(best);counts.push(w.size);
 if(t===20){
  const chosen=[5,7,11,17,23,29,31,47,59,61,71,79,101,127,151,211];
  const key=chosen.reduce((s,p)=>s|(1n<<BigInt(P.indexOf(p))),0n);
  if(!w.has(key))throw Error('literal witness');
 }
}
if(String(sizes)!=='0,4,4,8,8,8,9,10,11,13,13,13,13,13,13,14,15,15,15,15,16'||
   String(counts.slice(11))!=='160,30,25,25,20,117,72,63,45,2406')throw Error('frontier');
```
The computation concerns startup prefixes and a restricted observation model. It does not assert that these gaps follow at later primes or replace adjacency in a proof of Gilbreath.
