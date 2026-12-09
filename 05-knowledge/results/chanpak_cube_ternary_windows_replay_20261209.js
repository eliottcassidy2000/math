// 0,1,2,3 fixed spine; mask bits a,b,c flip 02,13,03.
const eq=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
const assert=(x)=>{if(!x)throw Error('check failed');};
const boards=[];
for(let B=0;B<8;B++){
 const a=Array.from({length:4},(_,i)=>Array.from({length:4},(_,j)=>+(i<j)));
 [[0,2],[1,3],[0,3]].forEach(([i,j],k)=>{if(B>>k&1){a[i][j]=0;a[j][i]=1;}});
 const S=15,paths=[];
 function roster(r,v,mask,len){paths[r].push([v,mask,len]);for(let j=0;j<4;j++)if(!(mask>>j&1)&&a[v][j])roster(r,j,mask|1<<j,len+1);}
 for(let i=0;i<4;i++){paths.push([]);roster(i,i,1<<i,1);}
 const h=Array.from({length:16},(_,M)=>M===0?1:paths.flat().filter(z=>z[1]===M).length);
 const Q=paths.map(P=>P.reduce((s,x)=>s+h[S^x[1]],0));
 const stats={};
 for(let r=0;r<4;r++)for(let u=0;u<4;u++)if(u!==r){
  let A=0,Bb=0;
  const C=paths[r].filter(p=>p[0]===u&&p[2]%2).reduce((s,x)=>s+h[S^x[1]],0);
  for(const p of paths[r])for(const q of paths[u])if(!(p[1]&q[1])){
   const k=h[S^(p[1]|q[1])]; A+=k; Bb+=k*((p[2]%2?-1:1)+(q[2]%2?-1:1));
  }
  stats[""+r+u]=[2*Q[r]+Q[u],2*A,h[15]+Bb-2*C];
 }
 boards.push({H:h[15],Q,stats});
}
let hits=[],gains=0;
for(let b=0;b<8;b++)for(let j=0;j<3;j++){
 const k=b^(1<<j);if(k<b)continue;const s=boards[b],t=boards[k];
 if(Math.abs(s.H-t.H)!==2)continue;gains++;
 assert(s.Q.every((q,i)=>q!==t.Q[i]));
 for(const i in s.stats)if(s.stats[i][0]===t.stats[i][0]&&s.stats[i][1]===t.stats[i][1])hits.push([b,k,i,s.stats[i],t.stats[i]]);
}
assert(gains===6);
assert(eq(hits,[[0,1,"02",[18,12,-3],[18,12,-1]],[0,2,"13",[9,4,-3],[9,4,-1]]]));
assert(eq(boards[2].stats["12"],[9,4,1]));

const duads=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)duads.push([i,j]);
const E=[];for(let i=0;i<10;i++)for(let j=i+1;j<10;j++)if(duads[i].every(a=>!duads[j].includes(a)))E.push([i,j]);
const id=(i,j)=>E.findIndex(([a,b])=>Math.min(i,j)===a&&Math.max(i,j)===b),c=[];
function walk(P){
 if(P.length===5){if(id(P[4],P[0])>=0&&P[1]<P[4])c.push(P);return;}
 for(let v=P[0]+1;v<10;v++)if(!P.includes(v)&&id(P.at(-1),v)>=0)walk(P.concat(v));
}
for(let i=0;i<10;i++)walk([i]);
assert(E.length===15&&c.length===12);
const K=c.map(P=>c.findIndex(Q=>Q.every(v=>!P.includes(v))));
assert(K.every((j,i)=>j>=0&&K[j]===i));
const masks=c.map(P=>{let mask=0,req=0;for(let i=0;i<5;i++){const u=P[i],v=P[(i+1)%5],j=id(u,v);mask|=1<<j;if(u>v)req|=1<<j;}return [mask,req];});
let mx=0,mw=0;
for(let o=0;o<1<<15;o++){
 const v=masks.map(([m,r])=>(o&m)===r||(o&m)===(m^r));
 const k=v.filter(Boolean).length, p=v.filter((w,i)=>w&&K[i]>i&&v[K[i]]).length;
 mx=Math.max(mx,k);mw=Math.max(mw,1+2*k+4*p);
}
assert(mx===4&&mw===13);
console.log({gains,hits,petersen:{pentagons:c.length,maxDirected:mx,maxWeight:mw}});
