let seed=20261214, checks=0,trials=0;
function rnd(n){seed=(Math.imul(1664525,seed)+1013904223)>>>0;return seed%n;}
function graph(n){return Array.from({length:n},()=>new Uint8Array(n));}
const insert=(G,a,b)=>G[a][b]=G[b][a]=1;
function common(G,a,b){let P=[];for(let i=0;i<G.length;i++)if(G[a][i]&&G[b][i])P.push(i);return P;}
const triangle=(G,a,b,c)=>{insert(G,a,b);insert(G,b,c);insert(G,c,a);};
function good(G,cap){for(let a=0;a<G.length;a++)for(let b=a+1;b<G.length;b++)if(G[a][b]){const d=common(G,a,b).length;if(d===0||d>cap)return false;}return true;}
function test(G,M){
 if(!good(G,1))throw Error('initial');
 const P=M.map(([a,b])=>common(G,a,b)), conflict=M.map(()=>new Set());
 if(P.some(Q=>Q.length<1||Q.length>2))throw Error('proposal');
 for(let i=0;i<M.length;i++)for(let j=i+1;j<M.length;j++){
  if(M[i].some(u=>P[j].includes(u)&&M[j].some(v=>P[i].includes(v)&&G[u][v]))){conflict[i].add(j);conflict[j].add(i);}
 }
 if(conflict.some(r=>r.size>2))throw Error('degree');
 let opt=0;
 for(let mask=0;mask<1<<M.length;mask++){
  const N=G.map(a=>a.slice());let k=0,allowed=true;
  for(let i=0;i<M.length;i++)if(mask>>i&1){k++;insert(N,...M[i]);if([...conflict[i]].some(j=>mask>>j&1))allowed=false;}
  if(good(N,2)!==allowed)throw Error('prediction');
  if(allowed)opt=Math.max(opt,k);checks++;
 }
 if(3*opt<M.length)throw Error('bound');trials++;return opt;
}
const prism=graph(9);triangle(prism,0,1,2);triangle(prism,3,4,5);
for(let i=0;i<3;i++)triangle(prism,i,3+i,6+i);
if(test(prism,[[0,4],[1,5],[2,3]])!==1)throw Error('sharp prism');
for(let t=0;t<120;t++){
 const n=14+rnd(11),G=graph(n);
 for(let i=0;i<3*n*n;i++){let a=rnd(n),b=rnd(n),c=rnd(n);
 if(a===b||b===c||a===c)continue;
 if(G[a][b]||G[b][c]||G[c][a]||common(G,a,b).length||common(G,b,c).length||common(G,c,a).length)continue;
 triangle(G,a,b,c);
 }
 const free=[...G.keys()],M=[];
 while(free.length){let a=free.splice(rnd(free.length),1)[0],b=free.findIndex(v=>!G[a][v]&&[1,2].includes(common(G,a,v).length));if(b>=0)M.push([a,free.splice(b,1)[0]]);}
 test(G,M);
}
console.log({trials,checks});
