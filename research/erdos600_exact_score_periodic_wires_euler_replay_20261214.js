let seed=30013;
const rnd=n=>(seed=(Math.imul(seed,1103515245)+12345)>>>0,(seed>>>11)%n);
function go(p,L,closed){
 const q=2,sz=p*q, ar=[];
 const U=Array.from({length:sz},()=>rnd(17)-8),B=Array.from({length:sz},(_,i)=>2*(i%q)-1);
 for(let i=0;i<sz;i++)for(let j=0;j<q;j++)ar.push([i,((Math.floor(i/q)+1)%p)*q+j,rnd(19)-9]);
 const made=new Set(),given=new Set(),X=ar.map(()=>0);
 for(let a=0;a<q;a++){
   function walk(x,k,b,s){if(k===L){if(!closed||x===a)given.add((b+(closed?0:B[x]))+','+(s+(closed?0:U[x])));return;}
      for(const [j,l,w] of ar)if(j===x)walk(l,k+1,b+B[j],s+U[j]+w);}
   walk(a,0,0,0);
 }
 function scan(i,left){
  if(i<ar.length){for(let k=0;k<=left;k++){X[i]=k;scan(i+1,left-k);}return;}
  if(left)return;
  const d=U.map(()=>0),adj=U.map(()=>new Set());let b=0,s=0;
  for(let j=0;j<X.length;j++)if(X[j]){const [u,v,w]=ar[j],m=X[j];d[u]+=m;d[v]-=m;adj[u].add(v);adj[v].add(u);b+=m*B[u];s+=m*(U[u]+w);}
  for(let a=0;a<q;a++)for(let end=0;end<q;end++){
   const e=(L%p)*q+end;if(closed&&e!==a)continue;
   if(d.some((v,k)=>v!==+(k===a)-+(k===e)))continue;
   const vis=new Set([a]),front=[a];for(let j=0;j<front.length;j++)for(let k of adj[front[j]])if(!vis.has(k)){vis.add(k);front.push(k);}
   if(adj.some((v,j)=>v.size&&!vis.has(j)))continue;
   made.add((b+(closed?0:B[e]))+','+(s+(closed?0:U[e])));
  }
 }
 scan(0,L);
 if(made.size!==given.size||[...made].some(z=>!given.has(z)))throw Error([p,L,closed,given,made]);
}
let trials=0;for(let i=0;i<120;i++){
 const p=1+rnd(3),L=1+rnd(6),closed=L%p===0&&rnd(2)===1;go(p,L,closed);trials++;
}
console.log(trials);
