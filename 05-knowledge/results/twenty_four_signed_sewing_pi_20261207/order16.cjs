// Exact continuation: 1,856 order-16 blue loop classes.
function sew(n){
 const k=n>>1,z=n-1,p=Array.from({length:n},()=>[]),R=[],C=[],F=Array.from({length:n},()=>[]),V=[];
 for(let i=0;i<n;i++)for(let j=i+2;j<n;j++)if(i+j<=z){let v=V.length;V.push([i,j]);p[i][j]=p[z-j][z-i]=v;}
 const m=V.length;
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){if(j==i+1)p[i][j]=m;F[i][j]=F[j][i]=+(j!=i+1);R.push(i);C.push(j);}
 let sigma=new Int32Array(n),A=new Int32Array(m+1),D=new Int32Array(m+1),solutions=[],reasons={edge:0,end:0},calls=0,rankHist={},foldHist={};
 function root(i){while(A[i]!==i)i=A[i];return i;}
 function val(i){let v=0;while(A[i]!==i){v^=D[i];i=A[i];}return v;}
 function unite(i,j,c){let a=root(i),b=root(j),e=val(i)^val(j)^c;if(a===b)return e===0;A[a]=b;D[a]=e;return true;}
 function run(){calls++;for(let a=0;a<=m;a++){A[a]=a;D[a]=0;}
 for(let b=0;b<R.length;b++){
  let i=R[b],j=C[b],x=sigma[i],y=sigma[j],q=+(x>y);
  if(q){let t=x;x=y;y=t;}
  if(!unite(p[i][j],p[x][y],q^F[x][y]^+(p[i][j]===m)^+(p[x][y]===m))){reasons.edge++;return;}
 }
 if(!unite(p[0][z],m,1)){reasons.end++;return;}
 let set=new Set();for(let b=0;b<m;b++)if(root(b)!==root(m))set.add(root(b));
 let folds=Array.from(sigma.slice(0,k),x=>Math.min(x,z-x)).join(",");
 foldHist[folds]=(foldHist[folds]||0)+1; rankHist[set.size]=(rankHist[set.size]||0)+1;
 let free=[...set];for(let c=0;c<2**free.length;c++){let u=0n;for(let b=0;b<m;b++){let f=free.indexOf(root(b)),d=val(b)^(f<0?val(m):((c>>f)&1));if(d)u|=1n<<BigInt(b);}
 solutions.push([String(u),Array.from(sigma),set.size]);}
 }
 function dfs(a,mask){if(a===k){run();return;}for(let w=mask;w;w&=w-1){let b=w&-w,j=31-Math.clz32(b);sigma[a]=j;sigma[z-a]=z-j;dfs(a+1,mask^b^(1<<(z-j)));}}
 dfs(0,(1<<n)-1);return {n,calls,reasons,rankHist,foldHist,solutions};
}
function dedup(n,solutions){
 let z=n-1,k=n>>1,L=[];for(let i=0;i<n;i++)for(let j=i+2;j<n;j++)if(i+j<=z)L.push([i,j]);
 function board(t){t=BigInt(t);let r=Array(n).fill(0);for(let i=0;i<z;i++)r[i]|=1<<(i+1);for(let b=0;b<L.length;b++){let [i,j]=L[b];if(t&(1n<<BigInt(b))){r[i]|=1<<j;r[z-j]|=1<<(z-i);}else{r[j]|=1<<i;r[z-i]|=1<<(z-j);}}return r;}
 function color(r){
  let c=Array(n).fill(0),logs=[];
  for(let t=0;t<n;t++){let h=r.map((row,i)=>{let d=Array(Math.max(...c)+1).fill(0);for(let j=0;j<n;j++)d[c[j]]+=(row>>j)&1;return [c[i],...d].join(",");});let s=[...new Set(h)].sort();logs.push(h.slice().sort().join(";"));let y=h.map(v=>s.indexOf(v));if(s.length===Math.max(...c)+1){c=y;break;}c=y;}
  return [logs.join("/"),c];
 }
 function iso(r,s,c,d){let p=Array(n).fill(-1);function rec(a,free){if(a===k)return true;for(let u=free;u;u&=u-1){let b=u&-u,j=31-Math.clz32(b),j2=z-j;if(c[a]!=d[j]||c[z-a]!=d[j2]||((r[a]>>(z-a)^s[j]>>j2)&1))continue;
  let ok=true;for(let i=0;i<a;i++)for(let x of [i,z-i])if(((r[a]>>x^s[j]>>p[x])|(r[z-a]>>x^s[j2]>>p[x]))&1)ok=false;
  if(ok){p[a]=j;p[z-a]=j2;if(rec(a+1,free^b^(1<<j2)))return true;}}
  return false;}return rec(0,(1<<n)-1);}
 let buckets=new Map(),count=0,pairs=0;for(let t of new Set(solutions.map(x=>x[0]))){let r=board(t),[g,c]=color(r);if(!buckets.has(g))buckets.set(g,[]);let choices=buckets.get(g);let same=false;for(let [s,d] of choices){pairs++;if(iso(r,s,c,d)){same=true;break;}}if(!same){choices.push([r,c]);count++;}}
 let h={},affine=0,fg={},types={};for(let [_,p] of solutions){let f=p.slice(0,k).map(x=>Math.min(x,z-x)).join(",");(fg[f]??=[]).push(p.slice(0,k).reduce((v,x,i)=>v+((x>=k)<<i),0));let a=[],seen=new Set();for(let i=0;i<n;i++)if(!seen.has(i)){let j=i,c=0;while(!seen.has(j)){seen.add(j);j=p[j];c++;}a.push(c);}let ct=a.sort((a,b)=>a-b).join("+");types[ct]=(types[ct]||0)+1;}
 for(let v of Object.values(fg)){h[v.length]=(h[v.length]||0)+1;let a=new Set(v.map(x=>x^v[0]));if([...a].every(x=>[...a].every(y=>a.has(x^y))))affine++;}
 return {count,pairs,buckets:buckets.size,h,affine,types};
}
const d=sew(16),a=dedup(16,d.solutions);
if(d.calls!==10321920||d.solutions.length!==1856||a.count!==1856||a.buckets!==1856||a.affine!==232||a.h[8]!==232||a.types[16]!==1856)throw Error('order-16 record');
console.log(JSON.stringify({calls:d.calls,solutions:d.solutions.length,rank:d.rankHist,...a}));
