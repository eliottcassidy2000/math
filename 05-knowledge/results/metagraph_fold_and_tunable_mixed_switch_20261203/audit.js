'use strict';

const assertion=(b,s)=>{if(!b)throw Error(s);};
const arr=n=>Array.from({length:n},(_,i)=>i);
function* perms(L){if(L.length===0){yield [];return;}for(const x of L)for(const p of perms(L.filter(y=>x!==y)))yield [x,...p];}
const e5=[[0,1],[2,0],[0,3],[0,4],[1,2],[1,3],[4,1],[3,2],[4,2],[4,3]];
const e4=[[1,0],[2,0],[0,3],[2,1],[3,1],[3,2]];
function skeleton(E,h,inset,F){
 const results=[];
 for(let k=0;k<4;k++){
  const a=Array.from({length:h+1},()=>Array(h+1).fill(0));
  for(const [u,v] of E)a[u][v]=1;
  F.forEach(([u,v],i)=>{if(k&(1<<i)){[a[u][v],a[v][u]]=[a[v][u],a[u][v]];}});
  for(let i=0;i<h;i++)if(inset.includes(i))a[i][h]=1;else a[h][i]=1;
  const counts=arr(h+2).fill(0);
  for(const p of perms(arr(h)))for(let s=1;s<(1<<(h+1));s++){
   const w=[];let r=0;
   for(let j=0;j<=h;j++){if(s&(1<<j)){w.push(h);r++;}if(j<h)w.push(p[j]);}
   if(w.slice(1).every((v,i)=>a[w[i]][v]))counts[r]++;
  }
  while(counts.at(-1)===0)counts.pop();
  results.push(counts.slice(1));
 }
 return results;
}
const positive=skeleton(e5,5,[0,1],[[0,4],[4,2]]);
const negative=skeleton(e4,4,[0],[[2,1],[3,1]]);
assertion(JSON.stringify(positive)==="[[27,21,4],[23,21,4],[29,21,4],[33,25,4]]","positive");
assertion(JSON.stringify(negative)==="[[11,6],[11,6],[13,6],[9,5]]","negative");
console.log({positive,negative});
let seed=991817;
function bit(){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed>>>31;}
for(let m=1;m<=5;m++)for(const eps of [0,1])for(let trial=0;trial<150;trial++){
 const q=m*2+eps,T=Array.from({length:q},()=>Array(q).fill(0));
 const Q=Array.from({length:m},()=>Array(m).fill(null)),c=arr(m).map(()=>bit());
 for(let i=0;i<m;i++){
  T[2*i+c[i]][2*i+1-c[i]]=1;
  if(eps){T[2*i+c[i]][q-1]=1;T[q-1][2*i+1-c[i]]=1;}
  for(let j=i+1;j<m;j++){
   const t=bit()?i:j,h=t===i?j:i,b=bit();Q[t][h]=b;
   for(const v of [0,1]){T[2*t+b][2*h+v]=1;T[2*h+v][2*t+1-b]=1;}
  }
 }
 let actual=0,formula=0,ordinary=0,oddTerms=0;
 for(const p of perms(arr(m))){
  const need=arr(m).fill(-1);
  let compatible=true,all=true;
  function add(i,b){if(need[i]>=0&&need[i]!==b)compatible=false;else need[i]=b;}
  for(let r=0;r<m-1;r++){
   const i=p[r],j=p[r+1],ij=Q[i][j];
   if(ij!==null)add(i,ij);else{add(j,1-Q[j][i]);all=false;}
  }
  add(p.at(-1),c[p.at(-1)]);
  if(all)ordinary++;
  if(compatible){let w=2**need.filter(b=>b===-1).length;formula+=w;if(w===1)oddTerms++;}
  for(let x=0;x<1<<m;x++){
   const P=p.map((i,j)=>2*i+((x>>j)&1));
   if(P.slice(1).every((v,i)=>T[P[i]][v])&&((x>>(m-1))&1)===c[p.at(-1)])actual++;
  }
 }
 assertion(actual===formula&&oddTerms===ordinary&&ordinary%2===1,"fold");
}
console.log("1,500 folded random controls passed in odd and even order");
const a=257,b=1368;
assertion((56*a-24)**2>b*(2*a*a+56*a),"near-Moore bound");
