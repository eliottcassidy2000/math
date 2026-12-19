# Eight adaptive or fifteen fixed cells identify any elementary singleton history

The [four-update census](https://github.com/eliottcassidy2000/math/blob/a2e895e68bb2e611fde6ff5d260f57e790608b68/research/elementary-rules-singleton-143-orbits-four-update-certificate.md) distinguishes 143 full histories of the 256 elementary rules from the black singleton. How many individual binary cells in those four updates have to be read?

* **Adaptive: exactly eight.** Seven binary reads have only 128 leaves. A splitting search gives a depth-eight decision tree, checked below.
* **Fixed in advance: exactly fifteen.** One bank is [[1,-4],[1,-1],[1,0],[1,1],[2,-4],[2,-2],[2,-1],[2,0],[2,1],[2,2],[3,-1],[3,1],[4,-1],[4,0],[4,1]], with entries [tick, position] and the seed at position zero. This includes a background read at each of ticks 1 and 2; if the rule flips the background, these are actual informative cells, not defaults.

The fixed result is relative to the stated four-update window, not to cells at arbitrary later times. Both results identify the history, not the truth-table choices forever invisible from the singleton. The two budgets differ because later coordinates can depend on which indistinguishable classes remain.

## Standalone exact replay

Construct one bit mask of supporting columns for each unordered pair of different histories. A fixed bank is a hitting set for these masks. Superset masks are redundant; the 24 different reads up to polarity leave just 37 minimal constraints. Branch on an uncovered constraint: any valid bank must buy at least one of its bits. The adaptive search branches on the first coordinate instead, and rejects any branch with more rows than leaves.

```js
const raw=[];
for(let r=0;r<256;r++){
 let a=Array(19).fill(0),bg=0,s=[];a[9]=1;
 for(let t=1;t<=4;t++){
  a=a.map((x,i)=>r>>(((a[i-1]??bg)<<2)|(x<<1)|(a[i+1]??bg))&1);
  bg=r>>(7*bg)&1;
  s.push(...a.slice(5,14));
 }
 raw.push(s.join(""));
}
const R=[...new Set(raw)].map(s=>[...s].map(Number));
if(R.length!==143)throw Error("histories");
const col=[],where=[],U=(1n<<143n)-1n;
for(let p=0;p<36;p++){
 const c=R.reduce((s,row,i)=>s|(BigInt(row[p])<<BigInt(i)),0n);
 if(c!==0n&&c!==U&&!col.includes(c)&&!col.includes(c^U)){col.push(c);where.push(p);}
}
const words=R.map(r=>where.reduce((z,p,k)=>z|(r[p]<<k),0));
const pop=x=>{let n=0;while(x){x&=x-1;n++;}return n;};
const pairs=[...new Set(words.flatMap((a,i)=>words.slice(0,i).map(b=>a^b)))].sort((a,b)=>pop(a)-pop(b));
const minimal=[];
for(const x of pairs)if(!minimal.some(y=>(x&y)===y))minimal.push(x);
if(col.length!==24||minimal.length!==37)throw Error("compression");
function fit(mask,budget){
 const y=minimal.find(x=>(x&mask)===0);
 if(y===undefined)return true;
 if(!budget)return false;
 for(let k=0;k<24;k++)if((y>>k&1)&&fit(mask|(1<<k),budget-1))return true;
 return false;
}
const cells=[[1,-4],[1,-1],[1,0],[1,1],[2,-4],[2,-2],[2,-1],[2,0],[2,1],[2,2],[3,-1],[3,1],[4,-1],[4,0],[4,1]];
const bank=cells.reduce((b,[t,x])=>b|(1<<where.indexOf(9*(t-1)+x+4)),0);
if(pop(bank)!==15||minimal.some(x=>!(x&bank))||fit(0,14))throw Error("fixed optimum");
function split(S,d){
 if(S.length<=1)return true;
 if(S.length>2**d)return false;
 const C=[];
 for(let k=0;k<24;k++){
  const a=[],b=[];
  for(const x of S)(x>>k&1?a:b).push(x);
  if(Math.max(a.length,b.length)<=2**(d-1))C.push([a,b]);
 }
 C.sort((x,y)=>Math.abs(x[0].length-x[1].length)-Math.abs(y[0].length-y[1].length));
 return C.some(([a,b])=>split(a,d-1)&&split(b,d-1));
}
if(!split(words,8))throw Error("adaptive optimum");
```
