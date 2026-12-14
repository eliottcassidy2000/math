const N=81,V=Array.from({length:N},(_,x)=>[1,3,9,27].map(p=>Math.floor(x/p)%3));
const D=[[1,0,0,1],[0,1,0,1],[0,0,1,1]].map(v=>v.join(""));
function graph(d){
 let nb=V.map(()=>[]),T=new Int16Array(N*N).fill(-1);
 for(let i=0;i<N;i++)for(let j=i+1;j<N;j++){
 const v=V[j].map((x,k)=>(x-V[i][k]+3)%3);if(v.reduce((s,x,k)=>s+x*x*(k===3?-1:1),0)%3)continue;
 const lead=v.find(Boolean),key=v.map(x=>x*lead%3).join("");if(D.slice(0,d).includes(key))continue;
 let h=0;for(let k=0;k<4;k++)h+=((6-V[i][k]-V[j][k])%3)*3**k;
 T[i*N+j]=T[j*N+i]=h;nb[i].push(j);nb[j].push(i);}
 return {nb,T};
}
const gs=[0,1,2,3].map(graph);
function base(g,seed){
 let seen=new Uint8Array(N),a=[];
 for(const s of seed)if(!seen[s]){seen[s]=1;a.push(s);}
 for(let k=0;k<a.length;k++){const i=a[k];for(const j of g.nb[i])if(seen[j]){const z=g.T[i*N+j];if(!seen[z]){seen[z]=1;a.push(z);}}}return a.length;
}
function square(g,h,seed){
 let seen=new Uint8Array(N*N),a=[];
 for(const s of seed)if(!seen[s]){seen[s]=1;a.push(s);}
 for(let k=0;k<a.length&&a.length<N*N;k++){
   const i=Math.floor(a[k]/N),j=a[k]%N;
   for(const u of g.nb[i])for(const v of h.nb[j])if(seen[u*N+v]){
    const z=g.T[i*N+u]*N+h.T[j*N+v];if(!seen[z]){seen[z]=1;a.push(z);}
   }
 }return a.length;
}

const bases=[[0,66,51,32,52,34],[0,36,73,33,63,15],[0,76,1,24,60,32,23],[0,35,63,24,14,62,13,43]], table=[[1,0,[[19,22],[56,9],[23,39],[50,34],[47,62]]],[1,1,[[75,41],[46,12],[78,5],[36,46],[3,12],[41,79]]],[2,0,[[14,48],[5,44],[23,14],[25,19],[52,25]]],[2,1,[[50,64],[29,64],[24,31],[76,10],[5,0],[4,67]]],[2,2,[[70,16],[33,51],[56,36],[75,3],[55,22],[43,80],[49,62]]],[3,0,[[65,60],[4,58],[24,73],[75,26],[26,52]]],[3,1,[[48,50],[51,73],[19,69],[73,56],[43,30],[40,7]]],[3,2,[[74,29],[39,68],[30,65],[34,31],[52,63],[69,80],[37,24]]],[3,3,[[26,33],[16,58],[41,43],[31,78],[17,78],[72,49],[37,49],[37,50]]]],diag=V.map((_,i)=>i*(N+1));
for(let d=0;d<4;d++){
 const g=gs[d],a=bases[d];
 if(a.length!==(d===0?6:5+d)||new Set(a).size!==a.length||base(g,a)!==N)throw Error('base '+d);
 const reach=new Set([0]), q=[0];
 for(const u of q)for(const v of g.nb[u])if(!reach.has(v)){q.push(v);reach.add(v);}
 if(reach.size!==N||!g.nb[0].length)throw Error('connectivity '+d);
}
for(const [d,r,pairs] of table){
 const g=gs[d],h=gs[r],a=pairs.map(([x,y])=>x*N+y);
 if(a.length!==5+r||new Set(a).size!==a.length||pairs.some(([x,y])=>x===y||!g.nb[x].some(z=>h.T[y*N+z]>=0)))throw Error('bridge '+d+','+r);
 if(square(g,h,[...diag,...a])!==N*N)throw Error('closure '+d+','+r);
}
console.log('4 one-factor and 9 mixed-factor exact certificates');
