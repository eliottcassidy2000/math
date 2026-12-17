# The 24-piece Mondrian chart has a literal Ferrers contact boundary

Use the named incidence graphs of [Slaughter's 24-piece rectangle](https://github.com/FreemanSlaughter/perfect-mondrian-rectangle) as encoded in [Euler's positive-area chart](https://github.com/eliottcassidy2000/math/blob/f6346d9b1df1dfdd16a77381fabce37c78b35ea6/research/mondrian-24-positive-area-contact-chambers.md). The coordinates below name vertices; they are not held fixed. We vary positive real areas and keep the tile-to-coordinate incidences, not the full adjacency list. This is not a count of perfect integer tilings.

**Exact atlas:** there are **60 generic labeled positive-contact graphs** and **369 including ties**. The 24 strict words of Euler's five selected comparisons coarsen the atlas: eight have one graph each, twelve have three and four have four. The original all-five-contact chamber is still a singleton.

## The moving seam

At height labeled 6930, the ordered tiles below the seam are (2,4,6,8,13), with four internal width breakpoints A=(2048,3456,5040,6888); above are (15,16,17), with two B=(2688,9408). Starting from contact 2–15, advance one index per breakpoint; at a tie advance both without visiting the skipped intermediate cell. A visited cell is a positive-length overlap. The endpoints 2–15 and 13–17 are fixed; the other 13 cells in the 5×3 grid are the variable contacts of this seam.

The only other moving contacts are two independent height switches: 11–18 versus 12–14, and 13–22 versus 14–17. Neither member of a pair is present on its wall. The reachability check below verifies that these comparisons decide every tile-pair contact in each chart: a strict separating path rules out contact, and with a shared endpoint contact is strict overlap on the other axis. Contract tied vertices and topologically order the rest to realize the whole chart. Rescale each rank axis to the desired positive box side.

Without ties there are binom(6,2)=15 seam shuffles. Swapping adjacent A and B adds or deletes exactly one box of a Ferrers diagram in a 2×4 rectangle. The width wall graph is that Young-lattice interval, with 20 edges. Taking the product with the square of height signs gives 60 vertices and 140 edges. The literal group-action model for the shuffle labels is S6 on 2-subsets, together with two C2 switches. It is not a geometric A5 action on the rectangle, and the group action on labels need not preserve adjacency in this chosen Ferrers graph.

There are 15 width walks with no ties, 20 with one and 6 with two. The two height choices each have three states, yielding 41×9 distinct masks. Of these, 6, 44, 119, 140, and 60 have 54 through 58 contacts, respectively. Across the atlas 51 contacts are always present, 17 vary, and 208 of the 276 pairs are impossible.

## Binary pair-contact queries, not dimension reads

In the generic chart the sharp counts are **7 fixed / 6 adaptive** clean, and **17 fixed / 7 adaptive** with one flagged erasure and no rereads. One wrong answer cannot be corrected, since some graphs differ in only two contacts. With ties allowed the clean counts are **17 fixed / 10 adaptive**; some graphs differ in only one contact, so an erasure already defeats the full bank.

Fixed costs add between factors, since each query is on one factor. The width factor costs 5 fixed clean or 13 fixed with one erasure, and the two height factors cost 2 or 4 together. With ties all 13 width queries and all 4 height queries are needed cleanly. Clean adaptive costs add by the product adversary (a response can always keep the queried factor's remaining depth at least one below its old depth). Width needs 4 clean, 5 with an erasure and 6 clean including ties. The height factors together need 2 clean, at most 3 with an erasure, and 4 clean including ties. For a seven-read strategy, do heights first. If both are clean, leave five reads for width; if one is erased, use its complementary contact and leave four clean width reads. Erasing the first query prevents a total budget of six, because five binary answers cannot distinguish 60 graphs.

## Exact replay

The first replay constructs all orders from the labeled DAGs and checks every pair with strict reachability; the second walks seam cells and independently computes budgets by finite minimax on distinct physical queries.

```js
const G=[[[[0,1],[1,2],[2,13],[2,4],[4,13],[4,5],[5,13],[5,7],[7,12],[12,13],[7,11],[11,12],[7,10],[10,11],[1,3],[3,9],[9,10],[11,13],[3,6],[6,8],[8,9],[10,13],[0,6],[8,13]],[0,768,2048,2688,3456,5040,5376,6888,7168,9408,11088,12663,14588,16128]],[[[0,10],[0,6],[0,1],[1,6],[1,2],[2,6],[2,3],[3,6],[3,4],[3,7],[4,5],[4,7],[5,6],[5,9],[6,10],[6,8],[6,11],[7,9],[8,10],[8,12],[8,11],[9,11],[10,12],[11,12]],[0,630,1330,2130,3282,4818,6930,7890,8250,10450,11550,12210,13200]]];
const geometry=(G)=>{
const seq=[];function walk(a,b,w){if(a===4&&b===2){seq.push(w);return;}if(a<4)walk(a+1,b,w+"A");if(b<2)walk(a,b+1,w+"B");if(a<4&&b<2)walk(a+1,b+1,w+"X");}walk(0,0,"");
function realize(axis,tests){
const [E,L]=G[axis], par=L.map((_,i)=>i),root=x=>par[x]===x?x:(par[x]=root(par[x]));
for(const [a,b,s] of tests)if(!s)par[root(L.indexOf(a))]=root(L.indexOf(b));
const rules=E.concat(tests.filter(x=>x[2]!==0).map(([a,b,s])=>s<0?[L.indexOf(a),L.indexOf(b)]:[L.indexOf(b),L.indexOf(a)])).map(([a,b])=>[root(a),root(b)]);
const rem=new Set(L.map((_,i)=>root(i))),pos=new Map();
while(rem.size){const x=[...rem].find(x=>rules.every(([a,b])=>b!==x||!rem.has(a)));if(x===undefined)throw Error("infeasible");pos.set(x,pos.size);rem.delete(x);}
const N=L.length,R=L.map((_,i)=>L.map((_,j)=>root(i)===root(j)));for(const [a,b] of rules)R[a][b]=true;for(let k=0;k<N;k++)for(let x=0;x<N;x++)for(let y=0;y<N;y++)R[x][y]||=R[x][k]&&R[k][y];return {p:L.map((_,i)=>pos.get(root(i))),le:(i,j)=>R[root(i)][root(j)]};
}
const raw=G.map((_,i)=>realize(i,[]));const out=[];for(const w of seq){const A=[2048,3456,5040,6888],B=[2688,9408],levels=[];let i=0,j=0;
for(const c of w)levels.push(c==="A"?[A[i++]]:c==="B"?[B[j++]]:[A[i++],B[j++]]);
const tt=[];for(let r=0;r<levels.length;r++){if(levels[r].length===2)tt.push([...levels[r],0]);if(r+1<levels.length)tt.push([levels[r][0],levels[r+1][0],-1]);}
const XX=realize(0,tt);
for(const s of [-1,0,1])for(const t of [-1,0,1]){
const YY=realize(1,[[4818,7890,s],[6930,10450,t]]);
const has=[];for(let a=0;a<24;a++)for(let b=a+1;b<24;b++){
 const E=[XX,YY],I=G.map(([edges])=>[...edges[a],...edges[b]]);
 const sep=I.map(([p,q,r,s],i)=>raw[i].le(q,r)||raw[i].le(s,p));if(+sep[0]+ +sep[1]!==1)throw Error("separation");
 const a0=sep[0]?0:1,b0=1-a0,[p,q,r,s]=I[a0],[f,g,h,k]=I[b0],Z=E[b0];
 if(q===r||s===p){const yes=Z.le(f,k)&&!Z.le(k,f)&&Z.le(h,g)&&!Z.le(g,h);
 const no=Z.le(k,f)||Z.le(g,h);if(!yes&&!no)throw Error("missing wall");}
 const [X,Y]=E.map((V,i)=>I[i].map(k=>V.p[k]));
 const touch=Z=>Z[1]===Z[2]||Z[3]===Z[0], overlap=Z=>Math.max(Z[0],Z[2])<Math.min(Z[1],Z[3]);
 if(touch(X)&&overlap(Y)||touch(Y)&&overlap(X))has.push((a+1)+"-"+(b+1));
}
out.push(has);}}
const union=new Set(out.flat()),fixed=out[0].filter(k=>out.every(a=>a.includes(k)));
return {counts:[out.length,new Set(out.map(a=>a.join(";"))).size,union.size,fixed.length], variable:[...union].filter(k=>!fixed.includes(k)).sort()};
};
const walk=()=>{
const L=[2,4,6,8,13],U=[15,16,17];
const width=(tie)=>{const ans=[];function f(i,j,s,w){s|=1<<(3*i+j);if(i===4&&j===2){ans.push({s:s&~(1|(1<<14)),w});return;}if(i<4)f(i+1,j,s,w+"A");if(j<2)f(i,j+1,s,w+"B");if(tie&&i<4&&j<2)f(i+1,j+1,s,w+"X");}f(0,0,0,"");return ans;};
const pop=m=>{let n=0;for(;m;m&=m-1)n++;return n};
function fixed(A,q,n){let D=[];for(let i=0;i<A.length;i++)for(let j=0;j<i;j++)D.push(A[i]^A[j]);
 let best=n+1,bank=0;
 for(let m=0;m<1<<n;m++){let p=pop(m);if(p<best&&D.every(x=>pop(x&m)>=q)){best=p;bank=m;}}
 return [best,bank];}
function adaptive(A,n,err){
 const F=A.reduce((s,_,i)=>s|(1n<<BigInt(i)),0n), C=Array.from({length:n},(_,j)=>A.reduce((s,a,i)=>s|((a>>j&1)?1n<<BigInt(i):0n),0n)), M=new Map();
 function go(a,b,e){if(!(a&(a-1n)))return 0;const k=a+"_"+b+"_"+e;if(M.has(k))return M.get(k);let m=Infinity;
 for(let j=0;j<n;j++)if(b>>j&1){const x=a&C[j],y=a^x;if(!x||!y)continue;const t=b^(1<<j);
 let q=Math.max(go(x,t,e),go(y,t,e));if(e&&q+1<m)q=Math.max(q,go(a,t,e-1));m=Math.min(m,1+q);}
 M.set(k,m);return m;}
 return go(F,(1<<n)-1,err);}
const a=width(false),b=width(true),WA=a.map(z=>z.s>>1),WB=b.map(z=>z.s>>1);
const edge=a.flatMap(z=>a.filter(w=>w.w>z.w&&w.w.split("").filter((c,i)=>c!==z.w[i]).length===2&&(()=>{const d=[...z.w].map((c,i)=>c===w.w[i]?-1:i).filter(i=>i>=0);return d[1]-d[0]===1;})())).length;
const hist={};for(const {s} of b)for(const x of [0,1,2])for(const y of [0,1,2]){const k=51+pop(s)+ +(x!==0)+ +(y!==0);hist[k]=(hist[k]??0)+1;}
const coarse={};for(const {w} of a){const f=[...w].flatMap((c,i)=>c==="B"?[i]:[]),k=[+(f[0]>0),+(f[0]<2),+(f[1]>4)].join("");coarse[k]=(coarse[k]??0)+1;}
return {width:[a.length,b.length,new Set(WA).size,new Set(WB).size],edge,graphEdges:4*edge+4*a.length,hist,coarse,fixed:[fixed(WA,1,13),fixed(WA,2,13),fixed(WB,1,13)],adaptive:[adaptive(WA,13,0),adaptive(WA,13,1),adaptive(WB,13,0)]};
};
const g=geometry(G), a=walk();
if(g.counts.join()!=="369,369,68,51"||a.width.join()!=="15,41,15,41"||
   a.edge!==20||a.graphEdges!==140||Object.values(a.hist).join()!=="6,44,119,140,60"||
   a.fixed.map(z=>z[0]).join()!=="5,13,13"||a.adaptive.join()!=="4,5,6"||
   Object.values(a.coarse).sort().join()!=="1,1,3,3,3,4")throw Error("contact atlas");
```
