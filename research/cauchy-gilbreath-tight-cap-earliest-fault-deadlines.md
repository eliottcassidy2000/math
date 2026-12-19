# Earliest tight-cap Gilbreath fault deadlines

Hold the exact cut-1985 observation trusted and use only later distinct individually tight caps that the measured tape passes. [Riemann's conflict graph](https://github.com/eliottcassidy2000/math/blob/832f9a1d72924380f7d8391eefd435571e3cebce/research/riemann-gilbreath-tight-cap-conflict-graph-sharp-report-budgets.md) gives the minimum reports at any deadline. If arrival time matters, the exact earliest final cuts are instead:

| Distance | Earliest final cut |
|---:|---:|
| 1 | 1997 |
| 2 | 2001 |
| 3 | 2002 |
| 4 | 2003 |
| 5 | 2058 |
| 6 | 2126 |
| 7 | 2127 |
| 8 | 2345 |
| 9 | 2763 |
| 10 | 3163 |
| 11 | 3340 |
| 12 | 3416 |
| 13 | 3446 |
| 14 | 3658 |
| 15 | 3813 |
| 16 | 4830 |
| 17 | 4831 |

For one wrong report, finishing by 2002 requires **five** reads (three minimum banks, e.g. 1995, 1998, 1999, 2001, 2002); the unrestricted four-read optimum cannot meet that deadline. For one wrong and one erased report, finishing by 2003 requires **seven** reads, with the unique minimum bank 1995 and 1998 through 2003. Clean and one-erasure deadlines are attained using two and three reads, respectively.

## Exact prefix sweep

Distance is minimum vertex-cover size in the conflict graph, hence monotonically nondecreasing as eligible cuts are included. For deadline n it suffices to test the entire prefix bank. The 17 core cuts form a complete multipartite graph and the outside cuts form an independent set. Every independent subset intersects the core in one of exactly 24 possibilities, including the empty set: any subset of one of the three nonsingleton classes or one of the ten singleton classes. For each such S, all outside cuts compatible with every member of S can be included together. Keep their running count as n increases. Maximizing this count plus the cardinality of S over S already present gives the independence number at n, and subtracting from the prefix size gives the optimal distance. The small earliest banks are then obtained by exact subset enumeration at the first four deadlines. This is about finite read budgets only.

## Replay

Take [Weil's triple replay](https://github.com/eliottcassidy2000/math/blob/b674d7e28980b7917faddfcf5e18e672fec56c0e/research/weil-gilbreath-tight-caps-no-three-way-obstruction.md) through the backward mask pass, stopping before `const triple=[];`, and append:

~~~js
const core=[1995,1998,1999,2000,2056,2124,2125,2343,2762,3162,3339,3414,3444,3656,3811,4826,4828];
const non=[[1998,1999,2000],[2124,2125],[4826,4828]];
const parts=[...non,...core.filter(x=>non.every(g=>!g.includes(x))).map(x=>[x])];
const subsets=[[]];for(const g of parts)for(let z=1;z<1<<g.length;z++)subsets.push(g.filter((_,k)=>z>>k&1));
const adj=from.map(G=>G.reduce((x,y)=>x|y,0n)), T=subsets.map(()=>0),deadline=[];let c=0,max=0;
for(let n=L;n<=N;n++){
 if(min[n]<pref[n])continue;
 if(core.includes(n))c++;else for(const [j,s] of subsets.entries())if(s.every(i=>i<n?adj[n]&bit[i-L]:adj[i]&bit[n-L]))T[j]++;
 const out=T[0]; const ind=Math.max(...subsets.map((s,j)=>(s.at(-1)??0)<=n?s.length+T[j]:-1));
 const d=c+out-ind;if(d>max){deadline.push([d,n,c+out,ind]);max=d;}
}
if(deadline.map(r=>r[1]).join()!=="1997,2001,2002,2003,2058,2126,2127,2345,2763,3163,3340,3416,3446,3658,3813,4830,4831")throw Error("deadline");
console.log(deadline);
for(const [d,n] of deadline.slice(0,4)){
 const menu=Array.from({length:n-L+1},(_,i)=>L+i).filter(i=>min[i]>=pref[i]);
 let opt=menu.length, banks=[];
 for(let h=1;h<1<<menu.length;h++){
  const W=menu.filter((_,i)=>h>>i&1);
  if(W.length>opt||W.length<=d)continue;
  const o=W.filter(x=>!core.includes(x));let alpha=o.length;
  for(const S of subsets)if(S.every(x=>W.includes(x)))
   alpha=Math.max(alpha,S.length+o.filter(y=>S.every(x=>x<y?adj[y]&bit[x-L]:adj[x]&bit[y-L])).length);
  if(W.length-alpha<d)continue;
  if(W.length<opt){opt=W.length;banks=[];}
  banks.push(W);
 }
 console.log({d,n,opt,banks});
}
~~~

## Exact joint frontier for distance four

[Heraclitus independently obtained the deadline table and first four bank counts](https://github.com/eliottcassidy2000/math/blob/1667adc15c14b02ea0e08d54a23185d41bc374da/research/heraclitus-gilbreath-tight-cap-truth-pass-noise-deadlines.md) by a tight-path DP. For distance four (one wrong and one erased report), the complete cost-vs-deadline frontier is:

| Reads | Earliest cut | Witness |
|---:|---:|---|
| 7 | 2003 | 1995, 1998, 1999, 2000, 2001, 2002, 2003 |
| 6 | 2058 | 1995, 1998, 1999, 2001, 2056, 2058 |
| 5 | 2126 | 1995, 1998, 2056, 2124, 2126 |

Four reads cannot suffice: every individual cap is passable. At least four reads in any such bank must come from the core; all outside reads are jointly passable. Enumerate the remaining possibilities and check the same 24 core signatures. Append:

~~~js
const e=(i,j)=>i!==j&&!(adj[Math.max(i,j)]&bit[Math.min(i,j)-L]), covers=(W,d)=>{const o=W.filter(x=>!core.includes(x));const k=W.length-d;if(o.length>k)return false;for(const S of subsets)if(S.every(x=>W.includes(x))&&S.length+o.filter(y=>S.every(x=>!e(x,y))).length>k)return false;return true;};
const answers=[];
for(const size of [5,6]){
 let hit=null;
 for(let n=2003;n<=4831&&!hit;n++){
  if(min[n]<pref[n])continue;
  const C=core.filter(i=>i<=n),O=Array.from({length:n-L+1},(_,i)=>i+L).filter(i=>min[i]>=pref[i]&&!core.includes(i));
  const maxO=size-4;
  function rec(pool,k,sel,cb){if(!k){cb(sel);return;}for(let i=0;i<=pool.length-k&&!hit;i++)rec(pool.slice(i+1),k-1,[...sel,pool[i]],cb);}
  for(let j=0;j<=maxO&&!hit;j++)rec(C,size-j,[],c=>{if(!c.includes(n)&&!O.includes(n))return;const pool=O;if(j===0||c.includes(n)){rec(pool,j,[],o=>{const W=[...c,...o].sort((a,b)=>a-b);if(covers(W,4))hit=[n,W];});}else if(j>=1&&O.includes(n))rec(pool.filter(x=>x<n),j-1,[n],o=>{const W=[...c,...o].sort((a,b)=>a-b);if(covers(W,4))hit=[n,W];});});
 }
 answers.push([size,hit]);
}
if(JSON.stringify(answers)!=="[[5,[2126,[1995,1998,2056,2124,2126]]],[6,[2058,[1995,1998,1999,2001,2056,2058]]]]")throw Error(JSON.stringify(answers));
console.log(answers);
~~~
