# Read 143 elementary singleton diagrams with 15 fixed or 8 adaptive cells

Wolfram [reported 143 complete patterns](https://wolframscience.com/nks/notes-6-6--uniqueness-of-patterns-in-cellular-automata/). The [four-update orbit certificate](https://github.com/eliottcassidy2000/math/blob/9a9439772f1a6955fa51366bc7ca0e676d6e2313/research/gauss-all-elementary-rules-exact-singleton-orbit-quotient.md) shows that ticks 0–4 distinguish all of them. How many cells actually need to be read?

**Exact minima:** 15 fixed cells, or 8 cells with feedback, for distinguishing the oriented diagrams from ticks 0–4. The eight-cell optimum holds even when observations must be in nondecreasing tick order, allowing several named cells in a tick. Outside the cone all cells of the same row are equivalent, so one exterior representative per row suffices. No statement here concerns the fixed center alone or any hidden initial configuration.

One optimal fixed panel reads:
- Tick 1: the three cone cells and one outside.
- Tick 2: the five cone cells and one outside.
- Tick 3: positions −1 and +1.
- Tick 4: positions −1, 0 and +1.

For the fixed lower bound, view each distinction between two diagrams as a set of cells on which they differ. A fixed panel must hit every such set. There are 9,631 distinct difference sets; 37 inclusion-minimal ones suffice. The exact recursion branches over the cells of an unhit set. Pairwise disjoint unhit sets give a safe pruning lower bound. The 14-cell search exhausts all branches. The adaptive lower bound is 2^7<143: any binary decision tree of depth seven has too few leaves. For the upper bound, the recursion on the set of compatible diagrams tries each nonconstant coordinate and recurses into both answer classes. The replay constructs a depth-eight tree, using capacity 2^d at remaining depth d to prune impossible branches.

## Standalone replay

```js
function step(r,s,b){
 const q=[];
 for(let j=-1;j<=s.length;j++) q.push(r>>((s[j-1]??b)*4+(s[j]??b)*2+(s[j+1]??b))&1);
 return [q,r>>(7*b)&1];
}
function trace(r,M){
 let s=[1],b=0,A=[];
 for(let t=0;t<=M;t++){A.push([s,b]);[s,b]=step(r,s,b);}
 return A;
}
function classes(M){
 const m=new Map();
 for(let r=0;r<256;r++){const key=JSON.stringify(trace(r,M));if(!m.has(key))m.set(key,[]);m.get(key).push(r);}
 return [...m.values()];
}

const cs=classes(4), pos=[];
for(let t=1;t<=4;t++)for(let x=-t;x<=t+1;x++)pos.push([t,x]);
const sig=cs.map(g=>{
 let a=0;const A=trace(g[0],4);
 pos.forEach(([t,x],i)=>{const [s,b]=A[t];if(s[x+t]??b)a|=1<<i;});
 return a;
});
const pc=x=>{let n=0;while(x){x&=x-1;n++;}return n;};
const D=[...new Set(sig.flatMap((x,i)=>sig.slice(i+1).map(y=>x^y)))].sort((a,b)=>pc(a)-pc(b));
const E=[];for(const x of D)if(!E.some(y=>(x&y)===y))E.push(x);
function fixed(F,d){
 if(!F.length)return true;
 if(!d)return false;
 let used=0,k=0;for(const x of F)if(!(x&used)){used|=x;if(++k>d)return false;}
 for(let b=F[0];b;b&=b-1){const p=b&-b;if(fixed(F.filter(x=>!(x&p)),d-1))return true;}
 return false;
}
const panel=new Set(["1,-1","1,0","1,1","1,2","2,-2","2,-1","2,0","2,1","2,2","2,3","3,-1","3,1","4,-1","4,0","4,1"]);
const B=pos.reduce((s,p,i)=>panel.has(p.join())?s|(1<<i):s,0);
if(cs.length!==143||D.length!==9631||E.length!==37||pc(B)!==15||!E.every(x=>x&B)||fixed(E,14))throw Error("fixed");
const masks=pos.map((_,j)=>sig.reduce((s,x,i)=>s|((x>>j&1)?1n<<BigInt(i):0n),0n));
const count=x=>{let n=0;while(x){x&=x-1n;n++;}return n};
function adaptive(S,d,t){
 const n=count(S);if(n<=1)return true;if(n>2**d)return false;
 const choices=masks.flatMap((b,i)=>{
  if(pos[i][0]<t)return [];
  const A=S&b,C=S^A,k=count(A);
  return k&&k<n&&Math.max(k,n-k)<=2**(d-1)?[[i,A,C,Math.abs(2*k-n)]]:[];
 }).sort((a,b)=>a[3]-b[3]);
 return choices.some(([i,A,C])=>adaptive(A,d-1,pos[i][0])&&adaptive(C,d-1,pos[i][0]));
}
if(!adaptive((1n<<143n)-1n,8,1))throw Error("adaptive");
```
