// node replay.js

function strong(a){let F=(1<<a.length)-1;for(let v=0;v<a.length;v++){let r=1<<v;for(let i=0;i<a.length;i++)for(let j=0;j<a.length;j++)if(r>>j&1)r|=a[j];if(r!==F)return false;}return true;}
function h(A){let n=A.length,F=(1<<n)-1,D=new Int32Array((F+1)*n);
for(let s=1;s<=F;s++)for(let i=0;i<n;i++)if(s>>i&1){let t=s^(1<<i);if(!t)D[s*n+i]=1;else for(let j=0;j<n;j++)if(A[i]>>j&1)D[s*n+i]+=D[t*n+j];}
return D.slice(F*n).reduce((s,x)=>s+x,0);}

function sig(A){
 let n=A.length,F=(1<<n)-1,C=Array(8).fill(0),tri=[];
 for(let s=1;s<=F;s++){
   let V=[];for(let i=0;i<n;i++)if(s>>i&1)V.push(i);
   if(V.length<3||V.length%2===0)continue;
   const v=V.shift(), cb=(i,mask)=>{if(!mask)return A[i]>>v&1; let t=0;for(let j of V)if((mask>>j&1)&&(A[i]>>j&1))t+=cb(j,mask^(1<<j));return t;};
   const k=cb(v,s^(1<<v));C[V.length+1]+=k;if(V.length===2&&k)tri.push(s);
 }
 let match=0;for(let i=0;i<tri.length;i++)for(let j=0;j<i;j++)if(!(tri[i]&tri[j]))match++;
 return [C[3],C[5],C[7],match];
}
for(let n of [6,7]){
 const forced=Array(n).fill(0);for(let i=0;i<n;i++)forced[i]|=1<<((i+1)%n);
 const es=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(!(forced[i]>>j&1)&&!(forced[j]>>i&1))es.push([i,j]);
 const hist={},fibres={},vault={};
 for(let m=0;m<1<<es.length;m++){const A=[...forced];for(let k=0;k<es.length;k++){let [i,j]=es[k];if(m>>k&1)A[j]|=1<<i;else A[i]|=1<<j;}
 const H=h(A);const w=sig(A);
 if(1+2*(w[0]+w[1]+w[2])+4*w[3]!==H)throw Error('cycle identity');
 (hist[H]??=new Set()).add(w.join());
  (fibres[[w[0],w[3]].join()]??=new Set()).add(H);
  if(n===7&&w[0]===12&&w[3]===8)vault[m]=H;
 }
 
 if(n===6){
   const expected=[15,17,19,23,25,27,29,31,33,37,41,43,45];if(expected.join()!==Object.keys(hist).join())throw Error('n6 spectrum');
   if([...hist[23]].sort().join(';')!=='5,4,0,1;6,5,0,0')throw Error('n6 profiles');
 }
 if(n===7){
  for(let x=25;x<=61;x+=2)if(!hist[x])throw Error('n7 interval');
  if(hist[23])throw Error('n7 floor');
  const p=[196,1253,1766,739,962,746,4841];
  for(let j=0;j<p.length;j++){if(vault[p[j]]!==131+2*j)throw Error('profile route');
  if(j&&(p[j]^p[j-1]).toString(2).replaceAll('0','').length!==3)throw Error('number of switches');}
  const queue=Object.keys(vault).map(Number).filter(x=>vault[x]===131),seen=new Set(queue);
  for(let j=0;j<queue.length;j++){
   const x=queue[j];if(vault[x]===143)throw Error('2-switch walk unexpectedly exists');
   for(let k=0;k<es.length;k++)for(let l=k;l<es.length;l++){
    const y=x^(1<<k)^(l===k?0:1<<l);
    if(!seen.has(y)&&vault[y]===vault[x]+2){seen.add(y);queue.push(y);}
   }
  }
  const lists=[...Array(11)].map((_,i)=>23+2*i);
  console.log({seven:lists.filter(H=>hist[H]),route:p,routeCounts:p.map(j=>vault[j]),oneOrTwoSwitchReachable:queue.length});
 }

}
const forced=Array.from({length:7},(_,i)=>1<<((i+1)%7)), es=[];
for(let i=0;i<7;i++)for(let j=i+1;j<7;j++)if(!(forced[i]>>j&1)&&!(forced[j]>>i&1))es.push([i,j]);
for(const [mask,S,tot] of [[16069,'9,16,4,2',1107],[16044,'9,17,3,2',1119]]){
 const A=[...forced];for(let k=0;k<es.length;k++){let [i,j]=es[k];if(mask>>k&1)A[j]|=1<<i;else A[i]|=1<<j;}
 if(h(A)!==67||sig(A).join()!==S)throw Error('long-length exchange');
 const B=A.map(row=>row|(1<<7)).concat([1<<8,(1<<7)-1]);
 if(h(B)!==tot||!strong(B))throw Error('triangle wrapper');
}
const overlap={};
for(let m=0;m<16;m++){
 let A=Array(5).fill(0),arcs=[[0,1],[1,2],[2,0],[0,3],[3,4],[4,0]];
 for(let a=1;a<=2;a++)for(let b=3;b<=4;b++)arcs.push((m>>(2*(a-1)+b-3)&1)?[a,b]:[b,a]);
 for(let [a,b] of arcs)A[a]|=1<<b;
 const c=sig(A)[0]-2;overlap[c]=(overlap[c]||0)+1;
}
if(JSON.stringify(overlap)!=='{"1":2,"2":12,"3":2}')throw Error('mixed triangle minimum');
console.log('Same-count length exchange, triangle wrapper, and rooted mixed triangle base verified.');

