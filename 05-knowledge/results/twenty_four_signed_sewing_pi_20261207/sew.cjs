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
function checkSew(n,sol){
 let k=n>>1,z=n-1,R=[],C=[];for(let i=0;i<n;i++)for(let j=i+2;j<n;j++)if(i+j<=z){R.push(i);C.push(j);}
 let seen=new Set(),mult={},rankGroups={},signCounts={},types={},symSizes=[],w=new Int32Array(n);
 const string=t=>String(t), known=new Set(sol.map(x=>x[0]));
 for(let [repr,p,rank] of sol){
  let fold=p.slice(0,k).map(e=>Math.min(e,z-e)).join(",");
  (rankGroups[fold]??=[]).push(p.slice(0,k).reduce((a,x,i)=>a+((x>=k)<<i),0));
  let type=[],done=new Set();for(let i=0;i<n;i++)if(!done.has(i)){let j=i,count=0;while(!done.has(j)){done.add(j);count++;j=p[j];}type.push(count);}
  type.sort((a,b)=>a-b);types[type]=(types[type]||0)+1;
  if(seen.has(repr))continue;
  let t=BigInt(repr),r=Array(n).fill(0);for(let i=0;i<z;i++)r[i]|=1<<(i+1);
  for(let i=0;i<R.length;i++){let a=R[i],b=C[i];if(t&(1n<<BigInt(i))){r[a]|=1<<b;r[z-b]|=1<<(z-a);}else{r[b]|=1<<a;r[z-a]|=1<<(z-b);}}
  let loopGroup=new Set(),cx=0;
  function rec(i,mask){
   if(i===k){if(!(r[w[k-1]]&(1<<w[k])))return;cx++;if(!(r[w[0]]&(1<<w[z])))return;
    let q=0n;for(let a=0;a<R.length;a++)if(r[w[R[a]]]&1<<w[C[a]])q|=1n<<BigInt(a);
    if(known.has(string(q)))loopGroup.add(string(q));return;}
   for(let u=i?mask&r[w[i-1]]:mask;u;u&=u-1){let b=u&-u,j=31-Math.clz32(b);w[i]=j;w[z-i]=z-j;rec(i+1,mask^b^(1<<(z-j)));}}
  rec(0,(1<<n)-1);if(!loopGroup.has(repr))throw Error("lost loop");
  for(let x of loopGroup)seen.add(x);mult[loopGroup.size]=(mult[loopGroup.size]||0)+1;symSizes.push(cx);
 }
 let groupHist={}, affine=0,linear={};for(let [f,x] of Object.entries(rankGroups)){groupHist[x.length]=(groupHist[x.length]||0)+1;let v=new Set(x.map(a=>a^x[0]));if([...v].every(a=>[...v].every(b=>v.has(a^b))))affine++;let key=[...v].sort((a,b)=>a-b).join(",");linear[key]=(linear[key]||0)+1;}
 return {mult,groupHist,affine,linear,types};}
for(let n of [4,6,8,10,12,14]){let d=sew(n);console.log(JSON.stringify({n,calls:d.calls,rank:d.rankHist,ports:d.solutions.length,folds:d.foldHist,...checkSew(n,d.solutions)}));if(process.argv.includes('--witnesses'))console.log(JSON.stringify(d.solutions));}