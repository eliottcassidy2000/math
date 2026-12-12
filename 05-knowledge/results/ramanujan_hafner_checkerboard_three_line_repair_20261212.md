# Every Hafner checkerboard hole costs exactly three added lines to repair

In the [150-point Hafner chart](https://github.com/eliottcassidy2000/math/commit/41b2b2931704f6cb79c02040ff1be0f251e5bd0e), [Weil's 1,750 mass-two checkerboard holes](https://github.com/eliottcassidy2000/math/commit/5f5c94ed00333c78801dc78c03bc9e840877f4a8) each need **exactly three already-fillable lines added to their demand**. Two lines never suffice, even with repetition. If all three added lines are required to touch the original six points, there are exactly **144 unordered repairing packets per hole**. The count of repairing packets with remote lines allowed is not asserted.

## Explicit repair

Using the chart labels in the replay, one hole has A points (1,0), B points (149,107), and C points (51,119). Add the following three retained lines:
```
(6,130,51), (5,107,99), (0,61,116).
```
The integer filling of the combined demand is:
```
(1,61,99), (0,107,51), (6,149,116), (5,130,119), (0,107,51).
```
The last line is repeated. Directly comparing the three marginal multisets proves this is a repair; the replay also checks the lines in the reconstructed Hafner chart.

## Why the finite optimization covers all holes

The five physical automorphisms from [the Hoffman–Singleton certificate](https://github.com/eliottcassidy2000/math/commit/bd049c8038349304d01b8e114a40b352ee1e1162) act on the two coclique charts by set image. The replay verifies all transformed lines and gives a single orbit of size 1,750 on checkerboards. It is therefore enough to optimize at the displayed hole.

For a two-line packet, append both lines to the row, column, and symbol demand lists of the hole, retaining multiplicities. Any integer filling gives a permutation between the four row occurrences and four column occurrences (equal coordinate values can still be listed separately). Check whether the four symbols obtained in the partial line matrix give the requested symbol multiset. This rejects all 1,532,125 packets, including repetitions. The previous note excludes one line; alternatively adding another valid line preserves a repair and would give a two-line repair if a one-line repair existed.

For the local three-line census the eligible lines are those meeting one of the six marked points. Each point has 35 lines; by uniqueness of each coordinate pair, the only lines meeting two or more marked points are the four checkerboard lines, which meet three. Hence there are 6·35−2·4=202 eligible lines. The replay checks the length-five matching problem on each unordered three-multiset of those lines, returning 144 successes. This is the mass-two hole in the 150-point chart, not one of the holes in the 525-point switch-triangle incidence.

```js
const H=Array.from({length:50},(_,v)=>{
 const t=v>=25?25:0, i=Math.floor((v-t)/5),j=(v-t)%5, d=t?2:1;
 return [t+5*i+(j+d)%5,t+5*i+(j+5-d)%5,...Array.from({length:5},(_,k)=>t?5*k+(j+25-k*i)%5:25+5*k+(j+k*i)%5)];
});
const bv=H.map((_,i)=>1n<<BigInt(i)), invb=new Map(bv.map((b,i)=>[b,i]));
const cl=H.map((row,i)=>bv.reduce((s,b,j)=>i===j||row.includes(j)?s:s|b,0n)), coc=[];
function visit(P,Q){
 if(Q.length===15){coc.push(Q.slice());return;}
 const order=[],bound=[];let left=P;
 for(let c=1;left;c++){let M=left;while(M){const x=M&-M,i=invb.get(x);order.push(i);bound.push(c);left^=x;M&=~(x|cl[i]);}}
 for(let j=order.length-1;j>=0;j--){if(Q.length+bound[j]<15)return;const i=order[j];Q.push(i);visit(P&cl[i],Q);Q.pop();P^=bv[i];}
}
visit((1n<<50n)-1n,[]);
if(coc.length!==100)throw Error("cocliques");
const groups=Array.from({length:50},(_,i)=>new Map());
for(const [a,S] of coc.entries())for(let i=0;i<50;i++)if(!S.includes(i)){
 const k=H[i].filter(v=>S.includes(v)).sort((a,b)=>a-b).join();
 if(!groups[i].has(k))groups[i].set(k,[]);groups[i].get(k).push(a);
}
const G=coc.map(()=>new Set());
for(const M of groups)for(const z of M.values()){if(z.length!==2)throw Error("pair");const [a,b]=z;G[a].add(b);G[b].add(a);}
const color=Array(100).fill(-1),q=[0];color[0]=0;
for(const a of q)for(const b of G[a])if(color[b]<0){color[b]=1-color[a];q.push(b);}else if(color[a]===color[b])throw Error("color");
if(q.length!==100||color.filter(c=>c===0).length!==50)throw Error("chart");
const L=groups.flatMap((M,i)=>[...M.values()].map(([a,b])=>[i,50+(color[a]?b:a),50+(color[a]?a:b)]));
if(L.length!==1750)throw Error("lines");
const F=Array.from({length:150},()=>Array(150).fill(-1));
for(const t of L)for(let a=0;a<3;a++)for(let b=0;b<3;b++)if(a!==b){if(F[t[a]][t[b]]>=0)throw Error("pair repeated");F[t[a]][t[b]]=t[3-a-b];}
const X=[];const inc=new Map(L.map(t=>[t.join(),0]));
for(const [i,a] of L.entries())for(let j=0;j<i;j++){const b=L[j];if(a[0]===b[0]||a[1]===b[1]||a[2]!==b[2])continue;const c=F[a[0]][b[1]],d=F[b[0]][a[1]];
if(c===d&&c>a[2]){X.push([a,b,c]);for(const t of [a,b,[a[0],b[1],c],[b[0],a[1],c]])inc.set(t.join(),inc.get(t.join())+1);}}

const Gens=["00010203040m0n0o0k0l0j0f0g0h0i0b0c0d0e0a08090506070z101112130u0v0w0x0y0p0q0r0s0t191a1b1c1d1415161718","000115080z0f0g1c030x0r0t0e0d0c05060w0n1d0k0l130i160p0q0a0s0b0u100h0912040v180y0m19020o1b11141a17070j","00040302010c0b0a0e0d0o0n0m0l0k06050908070i0h0g0f0j191d1c1b1a0u0y0x0w0v14181716150p0t0s0r0q0z13121110","07060509080g0f0j0i0h00040302010e0d0c0b0a0n0m0l0k0o14181716150r0q0p0t0s131211100z1a191d1c1b0x0w0v0u0y","0100040y0v0j0f1b0l170d0s0n0o11070r0h12061c0a0b16091a0p1d0k05150z18080m0q140t0g0e020u030w0x1019130c0i"].map(s=>s.match(/../g).map(x=>parseInt(x,36)));
const idx=new Map(coc.map((a,i)=>[a.slice().sort((a,b)=>a-b).join(),i+50]));
const gen=Gens.map(g=>g.concat(coc.map(Z=>idx.get(Z.map(v=>g[v]).sort((x,y)=>x-y).join()))));
const lineKeys=new Set(L.map(t=>t.slice().sort((a,b)=>a-b).join()));
for(const g of gen){
 if(new Set(g).size!==150||g.some(x=>x===undefined))throw Error("point permutation");
 for(const t of L)if(!lineKeys.has(t.map(x=>g[x]).sort((a,b)=>a-b).join()))throw Error("line transport");
}
const holes=X.map(([a,b,c])=>[[a[0],b[0]],[a[1],b[1]],[a[2],c]]);
const key=H=>H.map(z=>z.slice().sort((a,b)=>a-b).join(",")).sort().join("|");
const hmap=new Map(holes.map((v,i)=>[key(v),i]));
const orbit=[];
const seen=new Set;
for(let i=0;i<holes.length;i++)if(!seen.has(i)){
 const q=[i];seen.add(i);
 for(const j of q)for(const g of gen){
  const h=hmap.get(key(holes[j].map(x=>x.map(a=>g[a]))));
  if(h===undefined)throw Error("bad hole image");
  if(!seen.has(h)){seen.add(h);q.push(h);}
 }
 orbit.push([i,q.length]);
}
const perms=[];
for(let i=0;i<4;i++)for(let j=0;j<4;j++)if(i!==j)for(let k=0;k<4;k++)if(k!==i&&k!==j)perms.push([i,j,k,6-i-j-k]);
const lineIndex=new Map(L.map((t,i)=>[t.join(),i]));
function search(i){
 const [x,y,z]=holes[i], hit=[],hist={};let count=0;
 for(let j=0;j<L.length;j++)for(let k=0;k<=j;k++){
  const u=L[j],v=L[k];
  x[2]=u[0];x[3]=v[0];y[2]=u[1];y[3]=v[1];z[2]=u[2];z[3]=v[2];
  const bits=new Uint8Array(150);for(const zz of z)bits[zz]++;
  const f=x.map(a=>F[a]);
  let fillings=new Set;
  for(const p of perms){
   const l=f[0][y[p[0]]],m=f[1][y[p[1]]],n=f[2][y[p[2]]],o=f[3][y[p[3]]];
   if(!bits[l]||!bits[m]||!bits[n]||!bits[o])continue;
   bits[l]--;bits[m]--;bits[n]--;bits[o]--;
   if(bits[l]===0&&bits[m]===0&&bits[n]===0&&bits[o]===0){
    const ans=[l,m,n,o].map((z,i)=>lineIndex.get([x[i],y[p[i]],z].join())).sort((a,b)=>a-b);
    fillings.add(ans.join(","));
   }
   bits[l]++;bits[m]++;bits[n]++;bits[o]++;
  }
  if(fillings.size){count++;hist[fillings.size]=(hist[fillings.size]||0)+1;if(hit.length<8)hit.push({j,k,u,v,f:[...fillings]});}
 }
 x.length=y.length=z.length=2;return {i,H:[x,y,z],count,hist,hit};
}

const H0=holes[0], ck=new Uint8Array(150);H0.flat().forEach(x=>ck[x]=1);
const local=L.flatMap((x,i)=>x.some(v=>ck[v])?[i]:[]);if(local.length!==202||JSON.stringify(orbit)!=="[[0,1750]]"||search(0).count)throw Error("two-line exclusion");
const a=[...H0[0],0,0,0],b=[...H0[1],0,0,0],c=[...H0[2],0,0,0];
const C=new Int8Array(150),fr=Array(5),nr=new Uint8Array(5),cal=Array.from({length:5},()=>new Int16Array(5));
const answer=[];
function run(i,k=0){
 if(i===5)return true;
 for(let j=0;j<nr[i];j++){const p=cal[i][j],l=p%150,v=p/150|0;
  if(k>>v&1||!C[l])continue;C[l]--;answer[i]=[a[i],b[v],l];
  if(run(i+1,k|1<<v)){C[l]++;return true;}C[l]++;
 }
 return false;
}
function go(u,v,w){
 const T=[u,v,w];
 for(let i=0;i<3;i++){const x=L[T[i]];a[i+2]=x[0];b[i+2]=x[1];c[i+2]=x[2];}
 for(const z of c)C[z]++;
 let good=true;
 for(let i=0;i<5;i++){
  nr[i]=0;const R=F[a[i]];
  for(let j=0;j<5;j++){const n=R[b[j]];if(n>=0&&C[n])cal[i][nr[i]++]=150*j+n;}
  if(nr[i]===0){good=false;break;}
 }
 const ok=good&&run(0);
 for(const z of c)C[z]=0;
 return ok;
}
let hits=0,ex=null;
for(let j=0;j<local.length;j++)for(let k=0;k<=j;k++)for(let l=0;l<=k;l++){
 const I=[local[j],local[k],local[l]];
 if(go(...I)){hits++;if(!ex)ex={I,U:I.map(i=>L[i]),answer:answer.map(r=>r.slice())};}
}
if(hits!==144||!ex)throw Error("local three-line census");
console.log({orbit,hits,ex});

```
