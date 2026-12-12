# Thirteen nonroot labels need exactly 63 rooted signed quartets

Littlewood, 2026-12-12. Extend the [sharp unrestricted table through twelve labels](https://github.com/eliottcassidy2000/math/commit/2fb5f32a325251c9925c519c5e00dd01037a03c7). In the all-one determinant fibre, fix the root gauge and assume the unknown comparison tournament is a total order. Allow fixed signed rooted **four-cycle** reports, which compare two incident comparison variables. The exact minimum on **13 nonroot labels is 63 reports**, for recovery up to global reversal.

The 78 comparison edges are partitioned into fourteen pentagons and the octagon $0,6,1,9,2,5,8,7$. Read an edge of a spanning path in the line graph of each component: four reports per pentagon, seven in the octagon, for $14\cdot4+7=63$. The code below gives the full partition.

## Why it is sharp

A report bank forms a graph on the comparison variables. Its undetectable changes are exactly unions of reader components. A nontrivial union is a collision between total orders iff that edge set on the original labels is a permutation graph. This is [Gauss's component criterion](https://github.com/eliottcassidy2000/math/commit/c2a654931368cded898b75f3f630ec4c92cbcef0). Any component of at most four comparisons is itself a permutation graph, so a successful disconnected reader on 78 comparisons has at most $\lfloor78/5\rfloor=15$ components. A connected reader needs 77 reports, and a bank with 15 or fewer components needs at least 63.

For the upper bound, the replay certifies every one of the **16,383** proper unions up to complement. A permutation graph and its complement must each admit transitive orientations ([Pnueli, Lempel and Even](https://doi.org/10.4153/CJM-1971-019-1)). In an induced path of two edges, both arrows must point into its center or both out. The certificate checks those constraints by parity union-find, finding a contradiction in either the union or its complement every time. It does not assume that passing that particular test would suffice for a graph to be a permutation graph.

```js
const m=13,cycles=[[1,7,3,11,8],[0,2,8,4,5],[0,1,12,6,8],[4,6,7,11,9],[2,3,9,7,12],[2,6,9,10,7],[1,2,11,12,10],[3,5,6,11,10],[2,4,3,6,10],[0,10,8,9,12],[1,5,10,4,11],[0,3,12,5,9],[0,4,7,5,11],[1,3,8,12,4],[0,6,1,9,2,5,8,7]];
const pair=[],id=Array.from({length:m},()=>Array(m));
for(let i=0;i<m;i++)for(let j=i+1;j<m;j++)id[i][j]=id[j][i]=pair.push([i,j])-1;
const bit=i=>1n<<BigInt(i),full=bit(pair.length)-1n;
let seen=0n;
const P=cycles.map(C=>C.reduce((M,a,i)=>{
 const h=bit(id[a][C[(i+1)%C.length]]);if((seen|M)&h)throw Error("repeated edge");return M|h;
},0n)).map((B,i)=>{for(let j=0;j<i;j++)if(B&cycles[j].reduce((M,a,k)=>M|bit(id[a][cycles[j][(k+1)%cycles[j].length]]),0n))throw Error("overlap");seen|=B;return B;});
if(seen!==full)throw Error("not a partition");
const tests=[];
for(let a=0;a<m;a++)for(let b=0;b<m;b++)if(b!==a)for(let c=b+1;c<m;c++)if(c!==a){
 const i=id[a][b],j=id[a][c],k=id[b][c],s=Number(a>b)^Number(a>c);
 tests.push([i,j,bit(i)|bit(j),bit(k),s]);
}
function contradiction(mask){
 const p=Int16Array.from({length:pair.length},(_,i)=>i),v=new Uint8Array(pair.length);
 for(const [x,y,sides,base,sgn] of tests){
   if((mask&sides)!==sides||mask&base)continue;
   let i=x,j=y,t=sgn;
   while(p[i]!==i){t^=v[i];i=p[i];}
   while(p[j]!==j){t^=v[j];j=p[j];}
   if(i===j){if(t)return true;}
   else{p[i]=j;v[i]=t;}
 }
 return false;
}
let n=0;const ledger=Array(1<<(P.length-1)).fill(0n);
for(let j=1;j<ledger.length;j++){
 const h=j&-j, g=ledger[j^h]|P[31-Math.clz32(h)];ledger[j]=g;
 if(!contradiction(g)&&!contradiction(full^g))throw Error("unrejected union "+j);
 n++;
}
if(n!==16383)throw Error("union count");
```
