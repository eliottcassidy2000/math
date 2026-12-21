# Prime-only startup: protect just the eighth Gilbreath bottom

**FINITE-EXACT.** Use the same first 45 prefixes, eight selected prime endpoints, and half-gap slack (t) as the [all-eight checkpoint census](https://github.com/eliottcassidy2000/math/blob/66dc607204ac61a997b770328fbed3a9b40f9ee9/research/heraclitus-gilbreath-eight-gap-prime-checkpoints-through-twenty-slack.md). A single bank forces each of its prime checkpoints strictly between the start and chosen end to occur in the tape. We now require only the *last* bottom to be binary. This is a weaker certification goal, not a statement about earlier bottoms.

For (t=0,ldots,20), the optimum widths and numbers of minimum banks are:
```
slack           0    1    2    3    4    5    6    7    8    9   10   11   12   13   14   15   16   17   18   19   20
checkpoints     0    1    1    3    4    4    7    7    7    9    9    9   10   10   11   13   13   13   13   13   14
banks           1    1    1    4    8    8  168   24    3   80   46   12   13   11   24 2382 1455  244  228  223 1120
```

At slack 20, the minimum is 14 rather than 16; there are 1,120 optimal terminal-only banks rather than 2,406 all-eight banks. Every minimum terminal bank contains 23 and 211. Only 23 is required in *every* valid bank, not just the minimum ones: 23 occurs as a singleton bad-tape skip set, while 211 does not. To see the converse, when a label is not a singleton, the bank of all other labels hits all nonempty clauses. One optimum is (7,17,23,29,31,43,47,59,79,97,113,127,149,211).

With one or two extra span units, the single checkpoint 23 suffices for the terminal goal, despite 5, 7, 11 and 23 all being necessary for the all-eight goal.

**Proof method.** Enumerate strictly increasing prime-index tuples. Keep the old-edge fold exact and retain a tape in the terminal hypergraph only if its eighth bottom exceeds 1. The selected and skipped primes partition the prime labels between endpoints, so valid banks are precisely the transversals of the skip hypergraph. Minimal edges suffice. The recursive search branches on each possible chosen label of the first unhit edge; every valid completion must take one. A visited-mask set removes duplicate search paths. The intersection of the distinct minimum banks gives the optimal core. Comparison: the [terminal composite-guard problem](https://github.com/eliottcassidy2000/math/blob/7607023b25b21456a2e64856bb44e6b882e9ac16/research/erdos-gilbreath-eight-span-terminal-absolute-and-hybrid-frontier.md) bans named composite values, whereas here the endpoints are already prime and a guard requires selecting a prime.

## Literal replay

The prime-packet parser is adapted from the upstream all-eight replay, with a separate terminal flag. No skip-matching inequality is used.

```js
const P=[];for(let p=3;p<=500;p+=2){let ok=true;for(let q=3;q*q<=p;q+=2)if(p%q===0){ok=false;break;}if(ok)P.push(p);}
const T=20,F=Array.from({length:T+1},()=>new Set),G=Array.from({length:T+1},()=>new Set),sizes=[],counts=[];let E=[];
for(let n=0;n<=44;n++){
 if(n){let g=(P[n]-P[n-1])/2,u=[g];for(const v of E){g=Math.abs(g-v);u.push(g);}E=u;}
 let m=n+8;while(P[m+1]<=P[n+8]+2*T)m++;
 const L=Array.from({length:9},(_,i)=>new Uint8Array(E.length+i));L[0].set(E);
 function step(d,i,chosen,bad,terminal){
  if(d===8){if(!bad)return;let e=i-1,exc=(P[e]-P[n+8])/2,z=((1n<<BigInt(e+1))-(1n<<BigInt(n+1)))^chosen;
   for(let t=exc;t<=T;t++){F[t].add(z);if(terminal)G[t].add(z);}return;}
  for(let j=i;j<=m-(7-d);j++){
   let x=(P[j]-P[i-1])/2;L[d+1][0]=x;
   for(let k=0;k<L[d].length;k++){x=Math.abs(x-L[d][k]);L[d+1][k+1]=x;}
   step(d+1,j+1,chosen|(1n<<BigInt(j)),bad||x>1,x>1);
  }
 }
 step(0,n+1,0n,false);
}

const pc=x=>{let n=0;for(;x;x&=x-1n)n++;return n}, unpack=x=>P.filter((p,j)=>(x>>BigInt(j))&1n);
function solve(set){
 const A=[];for(const z of [...set].sort((a,b)=>pc(a)-pc(b)))if(!A.some(a=>(a&z)===a))A.push(z);
 const req=A.filter(x=>!(x&(x-1n))).reduce((s,x)=>s|x,0n);
 let best=100,W=new Set,seen=new Set;
 function dfs(s){const n=pc(s);if(n>best||seen.has(s))return;seen.add(s);const z=A.find(x=>!(x&s));
  if(z===undefined){if(n<best){best=n;W=new Set;}W.add(s);return;}
  for(let m=z;m;m&=m-1n)dfs(s|(m&-m));}
 dfs(req);
 return {best,count:W.size, req:unpack(req), core:unpack([...W].reduce((a,b)=>a&b)), sample:unpack([...W][0]),A:A.length};
}

const out=G.map(solve);
if(out.map(x=>x.best).join()!=="0,1,1,3,4,4,7,7,7,9,9,9,10,10,11,13,13,13,13,13,14" ||
   out.map(x=>x.count).join()!=="1,1,1,4,8,8,168,24,3,80,46,12,13,11,24,2382,1455,244,228,223,1120" ||
   out[20].core.join()!=="23,211" || out[20].req.join()!=="23")throw Error("terminal frontier");
console.log(out);
```
