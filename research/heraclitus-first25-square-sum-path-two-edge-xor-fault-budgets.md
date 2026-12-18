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

## Feedback removes the locality penalty, without rereads

If queries can depend on previous reports, the at-most-two-edge model has sharp budgets **five with one erasure and seven with one wrong bit**, the same as unrestricted binary queries. These decision trees do not reread even the same query mask on a branch. This differs from the adaptive individual-edge model: no XOR of two variable edges is available there.

For one erasure, the adversary can erase the first response and leave all ten candidates; at least four further binary reports are needed. For one wrong bit, pad a worst-case depth-k tree to exactly k levels after its stopping times. Each path then generates k+1 different binary transcripts (no lie or the unique lie at each position, including padded positions). They are disjoint across paths: otherwise an identical transcript would require different outputs. In depth six, 70 transcripts cannot fit into 64. These lower bounds hold even for arbitrary adaptive binary queries.

In the following exact certificate a mask lists one or two variable edges, and w is its 10-bit signature, complemented when necessary to normalize path zero to report zero. Children are ordered [report 1, report 0, erased], with no erasure child in the lie tree. Empty nodes are legal only when at most one candidate remains. Verify using candidate masks A (no lie yet) and B (one consumed lie), or A alone with a flag for an unused erasure.

```js
const lie=[1,112,[3,904,[5,96,[9,910,[],[17,120,[257,392,[],[513,208,[],[]]],[]]],[9,910,[17,120,[],[257,392,[513,208,[],[]],[]]],[]]],[5,96,[513,208,[16385,80,[6,1000,[],[4,16,[],[]]],[9,910,[],[514,856,[],[]]]],[9,910,[],[16385,80,[514,856,[],[]],[]]]],[9,910,[17,120,[],[257,392,[],[2049,906,[],[]]]],[513,208,[6,1000,[4,16,[],[]],[]],[17,120,[16385,80,[],[]],[]]]]]],[3,904,[1025,496,[513,208,[5,96,[],[8193,240,[],[514,856,[],[]]]],[1026,632,[17,120,[],[257,392,[],[]]],[8193,240,[514,856,[],[]],[]]]],[257,392,[17,120,[],[1026,632,[32769,8,[],[]],[513,208,[],[]]]],[2,1016,[17,120,[32769,8,[],[]],[]],[2049,906,[6,1000,[],[]],[9,910,[],[]]]]]],[9,910,[10,6,[2049,906,[2050,2,[],[2052,1002,[],[]]],[2050,2,[2052,1002,[],[]],[]]],[257,392,[17,120,[],[513,208,[],[]]],[2049,906,[2,1016,[],[]],[12,1006,[],[]]]]],[5,96,[17,120,[257,392,[],[513,208,[],[]]],[]],[10,6,[2049,906,[],[12,1006,[],[]]],[17,120,[513,208,[],[]],[]]]]]]];
const erase=[1,112,[5,96,[513,208,[],[],[16385,80,[],[],[]]],[],[513,208,[6,1000,[],[],[]],[],[]]],[3,904,[1025,496,[513,208,[],[],[8193,240,[],[],[]]],[17,120,[],[],[257,392,[],[],[]]],[1026,632,[17,120,[],[],[]],[513,208,[],[],[]],[]]],[9,910,[2049,906,[],[],[2050,2,[],[],[]]],[],[2049,906,[],[10,6,[],[],[]],[]]],[257,392,[17,120,[],[513,208,[],[],[]],[]],[2049,906,[2,1016,[],[],[]],[9,910,[],[],[]],[]],[]]],[3,904,[17,120,[],[257,392,[513,208,[],[],[]],[],[]],[]],[5,96,[513,208,[],[],[]],[9,910,[2049,906,[],[],[]],[17,120,[],[],[]],[]],[]],[]]];
function verify(T,k,mode,a=1023,b=0,unused=1,used=new Set()){
 if(!T.length){if(pc(a|b)>1)throw Error("ambiguous");return}
 const [q,w,yes,no,skip]=T;
 if(!k||pc(q)>2||!q||used.has(q))throw Error("physical reread or depth");
 let bits=W.reduce((s,v,i)=>s|(parity(v,q)<<i),0);
 if((bits&1)!==0)bits^=1023;
 if(bits!==w)throw Error("signature");
 const U=new Set([...used,q]);
 if(mode==="lie"){
  verify(yes,k-1,mode,a&w,(b&w)|(a&~w),unused,U);
  verify(no,k-1,mode,a&~w,(b&~w)|(a&w),unused,U);
 }else{
  verify(yes,k-1,mode,a&w,0,unused,U);
  verify(no,k-1,mode,a&~w,0,unused,U);
  if(unused)verify(skip,k-1,mode,a,0,0,U);
 }
}
verify(lie,7,"lie");verify(erase,5,"erase");
```
