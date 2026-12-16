# The aligned three-hole 28-core fails a purely negative-side check

This is an independent local check, narrower in layout but weaker in hypotheses than the [positive-radius exclusion of all 28- and 29-cores in a Moore graph](https://github.com/eliottcassidy2000/math/blob/4a744d8fc2a4765f6429565f8f113e9d9cb29014/research/moore57-core28-excluded-by-positive-radius.md). Even in the relaxed grid problem, with no positive-contact cells specified, the aligned three-hole layout is impossible. This identifies a small local veto reusable in the remaining 30–31 cases; it does not rule those cases out.

Use the [forced bank partition](https://github.com/eliottcassidy2000/abstract-structures/blob/b68900aa6dfa3dd17c14dbe7fb5179d954fb63d4/abstract-concepts/moore57-core28-three-aligned-holes-force-row-bank-partition.md). Normalize the holes to (0,0),(0,1),(0,2). The three wing sites on row 0 have distinct new columns; label them by the forced matching to the three column wings. The external row coordinates of the column wings realize one of the five labeled equality partitions of three slots. The induced graph among those three wings has no triangle, hence is empty, a single edge, or a path. Joint permutation of the three hole columns and their corresponding labels gives exactly the exterior cases in the replay (allowing repetitions of equivalent cases). The five row-zero sites then entirely determine their inward bank: each intact row uses a permutation of five assignments and each center cannot reuse a column. The code places these banks and all incident edges of the column wings. It rejects edges with a shared line, a same-line two-step route, or a triangle or four-cycle; partial degrees are capped. All further edges can only join the twenty interior sites off row zero.

The tally of candidate wing banks passing these tests is 4,272 + 1,296 + 1,488 + 1,488 + 432 = **8,976**. In every bank some interior site has fewer legally available partners than the number still required to reach degree four. Thus no interior edge has to be chosen. This last shortfall is a one-site Hall test: a width-one marked neighborhood already witnesses infeasibility.

## Node.js replay

```js

for(const ext of [[5,6,7],[5,5,6],[5,6,5],[6,5,5],[5,5,5]]) {
const V=Array.from({length:25},(_,i)=>[i/5|0,i%5]).filter(([r,c])=>r||c>=3)
 .concat([[0,5],[0,6],[0,7],[ext[0],0],[ext[1],1],[ext[2],2]]);
const n=28, ix=(r,c)=>V.findIndex(([a,b])=>a===r&&b===c),bit=i=>1<<i;
const ids=Array.from({length:n},(_,i)=>i), bank=[22,23,24,0,1], cb=[25,26,27];
const pairs=ids.map(i=>ids.filter(j=>V[i][0]!==V[j][0]&&V[i][1]!==V[j][1]));
const C=pairs.map(p=>p.reduce((x,i)=>x|bit(i),0)), all=(1<<n)-1;
const adj=new Int32Array(n),deg=new Int8Array(n);
const put=(i,j,d)=>{adj[i]^=bit(j);adj[j]^=bit(i);deg[i]+=d;deg[j]+=d};
function good(i,j){
 if(!(C[i]&bit(j))||(adj[i]&bit(j))||deg[i]>=(i<22?4:5)||deg[j]>=(j<22?4:5))return false;
 if((adj[i]&adj[j])||(adj[i]&(all^C[j]))||(adj[j]&(all^C[i])))return false;
 for(let m=adj[i];m;m&=m-1)if(adj[31-Math.clz32(m&-m)]&adj[j])return false;
 return true;
}
const range=[0,1,2,3,4], perm=[];
function en(xs){if(xs.length===5)perm.push(xs);else for(const c of range)if(!xs.includes(c))en(xs.concat(c));}en([]);
let insideNodes=0,survived=[0,0,0],rec=0, cnt=[0,0,0], nodes=[0,0,0], wcount=0, wpass=0, witness=null;
for(const pattern of [[],[[0,1]],[[0,1],[1,2]]]){
 const t=pattern.length;
 for(let i=0;i<3;i++)put(22+i,25+i,1);
 let invalid=false;
 for(const [i,j] of pattern){if(!good(25+i,25+j)){invalid=true;break;}put(25+i,25+j,1);}
 if(invalid){adj.fill(0);deg.fill(0);continue;}
 function extend(row, used){
  if(row===5){
   cnt[t]++;
   function wing(){
    wcount++;
    let pick=null;
    for(let i=25;i<28;i++)if(deg[i]<5){
      const cand=pairs[i].filter(j=>j<22&&good(i,j));
      if(cand.length<5-deg[i])return;
      if(!pick||cand.length<pick[1].length)pick=[i,cand];
    }
    if(pick){
      const [i,cand]=pick, d=5-deg[i];
      function choose(pos,m){
       if(!m){wing();return;}
       for(let k=pos;k<=cand.length-m;k++){const j=cand[k];if(good(i,j)){put(i,j,1);choose(k+1,m-1);put(i,j,-1);}}
      } choose(0,d);return;
    }
    wpass++;
    // Necessary condition before placing any interior--interior edge.
    insideNodes++;
    for(let i=2;i<22;i++){
      const p=pairs[i].filter(j=>j>=2&&j<22&&good(i,j));
      if(p.length<4-deg[i])return;
    }
    survived[t]++;

   }
   wing();
   return;
  }
  for(const p of perm){
    if(p.some((c,k)=>used[k]&(1<<c)))continue;
    let i=0;
    for(;i<5;i++){const c=ix(row,p[i]);if(!good(bank[i],c))break;put(bank[i],c,1);}
    if(i===5){nodes[t]++;extend(row+1,used.map((u,k)=>u|(1<<p[k])));}
    while(i>0){i--;put(bank[i],ix(row,p[i]),-1);}
  }
 }
 extend(1,[1,2,4,8,16]);
 for(const [i,j] of pattern)put(25+i,25+j,-1);
 for(let i=0;i<3;i++)put(22+i,25+i,-1);
}
if(survived.some(Boolean))throw Error(JSON.stringify({ext,survived}));
console.log({ext,cnt,nodes,wcount,wpass,insideNodes,survived});
}

```
