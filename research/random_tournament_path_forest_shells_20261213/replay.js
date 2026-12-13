const ck=(yes,msg)=>{if(!yes)throw Error(msg)};
function fall(n,k){let x=1;while(k--)x*=n--;return x}
function fac(k){return fall(k,k)}
function* perms(a,i=0){if(i===a.length){yield a;return}
 for(let j=i;j<a.length;j++){[a[i],a[j]]=[a[j],a[i]];yield*perms(a,i+1);[a[i],a[j]]=[a[j],a[i]]}}
function* types(d,r=1,m=[]){if(d===0){yield m;return}
 if(2*r-1>d)return;
 for(let k=0;k*(2*r-1)<=d;k++)yield*types(d-k*(2*r-1),r+1,[...m,k])}
function stats(m){return [m.reduce((s,k,r)=>s+2*(r+1)*k,0),m.reduce((s,k)=>s+k,0),m.reduce((s,k)=>s*fac(k),1)]}
for(let n=2;n<=7;n++){
 const edges=[], b=Array.from({length:n},()=>Array(n));
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){b[i][j]=b[j][i]=1<<edges.length;edges.push([i,j])}
 const f=new Map();
 for(const p of perms(Array.from({length:n},(_,i)=>i))){
  for(let m=0;m<1<<(n-1);m++){let z=0,h=1;
   for(let i=0;i<n-1;i++)if(m>>i&1){z|=b[p[i]][p[i+1]];if(p[i]>p[i+1])h=-h}
   f.set(z,(f.get(z)||0)+h)
  }
 }
 const counts=new Map();
 for(const [z,h] of f){if(!h)continue;
  const adj=Array.from({length:n},()=>[]);
  edges.forEach(([i,j],k)=>{if(z>>k&1){adj[i].push(j);adj[j].push(i)}});
  const lengths=[], seen=new Set();let sign=1;
  for(let i=0;i<n;i++)if(adj[i].length===1&&!seen.has(i)){
   let q=-1,j=i,len=0;while(true){seen.add(j);const next=adj[j].find(x=>x!==q);if(next===undefined)break;
    if(j>next)sign=-sign;q=j;j=next;len++;
   } lengths.push(len)
  }
  ck(adj.every((xs,i)=>!xs.length||seen.has(i))&&lengths.every(x=>x%2===0),'bad support');
  const s=lengths.reduce((a,b)=>a+b,0), t=lengths.length;
  ck(h===sign*2**t*fac(n-s),'bad Walsh coefficient');
  let key=lengths.sort((a,b)=>a-b).join(',');counts.set(key,(counts.get(key)||0)+1);
 }
 for(let d=0;d<n;d++)for(const m of types(d)){
  const [s,c,a]=stats(m);if(s+c>n)continue;
  const key=m.flatMap((k,r)=>Array(k).fill(2*(r+1))).join(',');
  ck(counts.get(key)===fall(n,s+c)/(2**c*a),'bad count '+n+' '+key)
 }
 console.log('all permutation Fourier supports through order',n);
}
const values=[];
for(let d=0;d<=12;d++){
 let sum=0,exact=0,n=10000000;
 for(const m of types(d)){const [s,c,a]=stats(m);
  const weight=2**c/a;sum+=weight;exact+=weight*(fall(n,s+c)/n**(s+c))/(fall(n,s)/n**s)**2;
 }
 ck(Math.abs(sum-exact)<0.0001*Math.max(1,sum),'scaled variance');
 values.push(sum);
}
ck([1,2,2,10/3,14/3,94/15,394/45].every((x,i)=>Math.abs(values[i]-x)<1e-10),'shell constants');
console.log('variance constants through shell 12:',values);
