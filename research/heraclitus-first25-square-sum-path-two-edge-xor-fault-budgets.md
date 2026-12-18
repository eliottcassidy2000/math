# Ten square-sum paths: sharp fault budgets for two-edge XOR reads

The [unrestricted XOR budgets](https://github.com/eliottcassidy2000/math/blob/1a76fafe95fa83185b814e261bed6e8a30a2b82a/research/weil-first25-hamilton-paths-optimal-fault-reading-banks.md) are four clean reads, five with one erasure, and seven with one wrong bit. The clean construction already uses pairs of edges. The question is what happens if *every* read, including fault protection, can XOR at most two edges.

The exact fixed budgets are **4 clean, 7 with one erasure, and 11 with one wrong bit**. Repetition, single-edge reads, and constant reads cannot improve these lower bounds. The two new upper banks use only XORs of two distinct edges.

## Why the fault price increases

Orient each actual Hamilton path from leaf 18 and number the ten paths by the deterministic traversal below (the same numbering as in the pinned proof). Give ten pairs of paths these weights:
```
weight 2: (2,0), (2,1), (6,4), (9,1)
weight 1: (6,3), (6,5), (7,5), (8,7), (9,3), (9,8).
```
The total is 14. Every allowed physical query separates pairs of total weight at most 4, checked directly below. If the bank must have distance d, it must separate every pair at least d times; its total weighted separations are therefore at least 14d. Thus it uses at least ceil(14d/4) reads, giving seven and eleven for distances two and three. Constant physical edge bits can add a common complement to a query only, so it suffices to check at most two edges from the seventeen variable edges. The clean lower bound of four follows from the ten possible output words.

This is a common-weight certificate for both fault models. In the seven-read bank every query must attain weight four, and every weighted pair must be separated exactly twice. It makes the locality price visible: the larger XORs in the unrestricted parity code cannot be replaced by one equally local query apiece.

## Exact replay and banks

```js
const G=(a,b)=>b?G(b,a%b):a, E=[], A=Array.from({length:26},()=>[]);
for(let b=2;b<=25;b++)for(let a=1;a<b;a++)if([4,9,16,25,36,49].includes(a+b)){
 const i=E.length;E.push([a,b,G(a,b)]);A[a].push([b,i]);A[b].push([a,i]);
}
const paths=[];
function dfs(x,S,F,d){
 if(d===25){paths.push(F);return;}
 for(const [y,i] of A[x])if(!(S&(1<<y)))dfs(y,S|(1<<y),F|(1n<<BigInt(i)),d+1);
}
dfs(18,1<<18,0n,1);
if(paths.length!==10)throw Error("paths");
const ix=E.map((e,i)=>i).filter(i=>new Set(paths.map(f=>f>>BigInt(i)&1n)).size>1);
const word=f=>ix.reduce((a,i,j)=>a|(Number(f>>BigInt(i)&1n)<<j),0);
const W=paths.map(word),P=[];
for(let i=0;i<W.length;i++)for(let j=0;j<i;j++)P.push([i,j,W[i]^W[j]]);
const pc=x=>{let k=0;for(;x;x&=x-1)k++;return k};

const weight=new Map([[1,2],[2,2],[18,1],[19,2],[20,1],[26,1],[35,1],[37,2],[39,1],[44,1]]);
if([...weight.values()].reduce((a,b)=>a+b,0)!==14)throw Error("weight");
const parity=(w,r)=>pc(w&r)%2;
for(let i=0;i<ix.length;i++)for(let j=i;j<ix.length;j++){
 let r=(1<<i)|(1<<j), v=P.reduce((s,p,k)=>s+(weight.get(k)||0)*parity(p[2],r),0);
 if(v>4)throw Error("weight bound");
}
const bit=(a,b)=>{let j=ix.findIndex(i=>E[i][0]===a&&E[i][1]===b);if(j<0)throw Error("edge");return 1<<j};
const banks=[
 [[[1,3],[4,5]],[[3,6],[4,12]],[[3,13],[2,14]],[[2,7],[1,24]]],
 [[[3,6],[3,13]],[[1,8],[2,14]],[[1,3],[4,5]],[[3,6],[12,13]],[[2,7],[4,12]],[[4,5],[2,14]],[[2,7],[3,13]]],
 [[[4,5],[1,8]],[[3,6],[12,13]],[[2,7],[4,12]],[[2,7],[1,8]],[[3,6],[2,14]],[[3,6],[3,13]],[[4,5],[12,13]],[[1,3],[3,13]],[[3,13],[2,14]],[[1,3],[2,14]],[[4,5],[2,7]]]
];
for(let j=0;j<3;j++){
 const rs=banks[j].map(([a,b])=>bit(...a)^bit(...b));
 if(rs.some(x=>pc(x)!==2)||new Set(rs).size!==rs.length||
 Math.min(...P.map(p=>rs.reduce((s,r)=>s+parity(p[2],r),0)))!==j+1) throw Error("bank");
}
```

This is about reading an unknown path under a physical query constraint, not repairing the square-sum graph itself. The [size-25 Rule 90 crop test](https://github.com/eliottcassidy2000/math/blob/7ca8dadae09571bc2eb0a52397dfe9b094274c6d/research/heraclitus-first-25-rule90-joint-directed-symmetric-window.md) is a separate shared-probe benchmark: in both problems a short abstract binary code does not guarantee an equally short constrained read.
