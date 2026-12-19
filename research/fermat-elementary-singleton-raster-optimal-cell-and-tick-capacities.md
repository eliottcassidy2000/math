# Eight public singleton reads in strict raster order

The known [15 fixed or 8 unrestricted adaptive reads](https://github.com/eliottcassidy2000/math/blob/e4a8e8fb6616c72312b473c3f6e2fc5dc7a1a7eb/research/gauss-elementary-singleton-orbits-minimum-cell-panels.md) concern 143 full public elementary cellular automaton diagrams, all distinguished by four updates. [Weil](https://github.com/eliottcassidy2000/math/blob/1cc3288d333b5a04cb2fee8299a03226ae3dd2db/research/weil-singleton-panel-mirror-quotient-and-chronological-feedback.md) independently establishes eight in chronological row order with arbitrary within-row order. Here the reader goes **strictly left-to-right inside each row as well**, skipping any unread cells irrevocably. Read ticks 1 through 4 in order; each row includes one representative of the spatially uniform exterior, placed immediately to its right.

**Exact result.** The adaptive minimum is still eight. There are exactly two capacity vectors with total capacity eight that work in strict raster order: **(3,2,1,2)** and **(4,2,1,1)**. A two-read cap on the first row is impossible in depth eight even with every later cell available. Thus the minimum uniform cap per row is three. These capacities bound reads in a given row on every branch; different branches can choose different physical cells. The explicit search-selected first scheme has 8 leaves at depth 6, 89 at depth 7, and 46 at depth 8. Its root reads tick 1, site −1.

The lower bound of eight follows from 143>2^7. For the exact cap census a state records (compatible histories, remaining depth, next legal cell, last queried row, reads used in that row). At each node, choose any legal cell at or after the next legal one. The possible histories partition by its bit; both subtrees must succeed. Drop nonseparating tests and branches whose remaining capacity is too small. Each move raises the cell index, so recursion covers exactly all strict raster policies; the balance sort affects search order only. Cap vectors may be enumerated with components 0 through row lengths 4,6,8,10. A second replay follows every actual diagram through the constructed tree and checks the cap, the strict order, and the final singleton leaf. These tests observe only public diagrams; they are not predictions about a fixed Rule 30 column.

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

const masks=pos.map((_,j)=>sig.reduce((s,x,i)=>s|((x>>j&1)?1n<<BigInt(i):0n),0n));
const ALL=(1n<<143n)-1n;
const count=x=>{let n=0;while(x){x&=x-1n;n++}return n};
function solver(low,capacity,mode){
 let nstates=0;const mem=new Map();
 function sub(S,d,at){
   if((S&(S-1n))===0n)return true;
   const n=count(S); if(n>2**d||d===0)return false;
   const id=S.toString(36)+","+d+","+at; if(mem.has(id))return mem.get(id);
   const candidates=[];
   for(let i=0;i<masks.length;i++){
    if((mode==="row"?pos[i][0]:i)<at)continue;
    const A=S&masks[i],B=S^A;if(A===0n||B===0n)continue;
    const k=count(A),l=n-k;if(Math.max(k,l)>2**(d-1))continue;
    candidates.push([i,A,B,Math.abs(k-l)]);
   }
   candidates.sort((a,b)=>a[3]-b[3]);
   const yes=candidates.some(([i,A,B])=>{const next=mode==="row"?pos[i][0]:i+1;return sub(A,d-1,next)&&sub(B,d-1,next)});
   mem.set(id,yes);nstates++;return yes;
 }
 return [sub(ALL,capacity,low),nstates]
}

function capped(d,cap){
 const mem=new Map(),tree=new Map();
 function f(S,k,at,last,used){
  if((S&(S-1n))===0n)return true;
  if(k===0||count(S)>2**k)return false;
  const key=[S.toString(36),k,at,last,used].join("/");
  if(mem.has(key))return mem.get(key);
  const candidates=[];
  for(let i=at;i<pos.length;i++){
   const row=pos[i][0],r=row===last?used+1:1;
   if(r>cap[row-1])continue;
   const A=S&masks[i],B=S^A,c=count(A),e=count(B);
   if(c&&e&&Math.max(c,e)<=2**(k-1))candidates.push([i,A,B,r,Math.abs(c-e)]);
  }
  candidates.sort((a,b)=>a[4]-b[4]);
  for(const [i,A,B,r] of candidates)if(f(A,k-1,i+1,pos[i][0],r)&&f(B,k-1,i+1,pos[i][0],r)){
    mem.set(key,true);tree.set(key,i);return true
  }
  mem.set(key,false);return false;
 }
 return [f(ALL,d,0,0,0),mem.size,tree];
}

const [ok,,tree]=capped(8,[3,2,1,2]);if(!ok)throw Error("construction");
let buckets=Array(9).fill(0), starts=[];
for(let j=0;j<143;j++){
 let S=ALL,k=8,at=0,last=0,used=0;
 while((S&(S-1n))!==0n){
   const key=[S.toString(36),k,at,last,used].join("/"),i=tree.get(key);
   if(i===undefined||i<at)throw Error("non-raster");
   const row=pos[i][0];if(k===8)starts.push(pos[i].join(":"));
   S=(sig[j]>>i&1)?(S&masks[i]):(S&~masks[i]);
   used=row===last?used+1:1;if(used>[3,2,1,2][row-1])throw Error("cap");
   at=i+1;last=row;k--;
 }
 if(S!==(1n<<BigInt(j)))throw Error("leaf");
 buckets[8-k]++;
}
if(String(buckets)!=='0,0,0,0,0,0,8,89,46'||String([...new Set(starts)])!=='1:-1')throw Error('tree histogram');
if(capped(8,[2,6,8,10])[0])throw Error("first row must allow three");
const good=[];
for(let a=0;a<=4;a++)for(let b=0;b<=6;b++)for(let c=0;c<=8;c++)for(let d=0;d<=10;d++)
 if(a+b+c+d===8&&capped(8,[a,b,c,d])[0])good.push([a,b,c,d]);
if(JSON.stringify(good)!=="[[3,2,1,2],[4,2,1,1]]")throw Error("row capacities");
console.log({good,buckets});
```
