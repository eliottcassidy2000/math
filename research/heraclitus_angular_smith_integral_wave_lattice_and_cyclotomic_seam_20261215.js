function check(p,b,j){
 const P=BigInt(p),O=P**18n,mod=x=>(x%O+O)%O;
 const pw=(x,e)=>{let r=1n;while(e){if(e&1n)r=mod(r*x);x=mod(x*x);e>>=1n}return r};
 const eta=Array.from({length:p},(_,i)=>i?pw(BigInt(i),P**17n*BigInt(j)):0n);
 const lv=[[]],offset=[0];
 for(let t=1;t<=b;t++){const q=p**t;lv.push([...Array.from({length:q},(_,x)=>[1,x]),...Array.from({length:q/p},(_,x)=>[p*x,1])]);offset[t]=offset[t-1]+lv[t-1].length}
 const red=(v,t)=>v[0]===1?v[1]%p**t:p**t+(v[0]/p)%p**(t-1);
 const fibers=[[],[]];for(let t=2;t<=b;t++){fibers[t]=lv[t-1].map(()=>[]);lv[t].forEach((v,i)=>fibers[t][red(v,t-1)].push(i))}
 const M=lv.flatMap((vs,t)=>vs.map(v=>[v,t])), n=M.length;
 const cols=M.map(([v,e])=>M.map(([u,d])=>{const t=d+e-b;if(t<=0)return 0n;const q=p**t;const a=((u[0]*v[1]-u[1]*v[0])%q+q)%q;return a%(q/p)?0n:mod(P**BigInt(d-1)*eta[a/(q/p)])}));
 function coords(v,t,integ=true){
  if(t===1)return v;
  let s=[],w=[];
  for(const F of fibers[t]){let sum=F.reduce((z,i)=>z+v[i],0n);if(integ&&sum%P)throw Error("ambient column not in wave lattice");const a=sum/P;s.push(a);for(const x of F.slice(0,-1))w.push(mod(v[x]-a))}
  return [...coords(s,t-1,integ),...w];
 }
 for(const col of cols)for(let t=1;t<=b;t++)coords(col.slice(offset[t],offset[t]+lv[t].length),t);
 const wcols=[];
 for(let e=1;e<=b;e++){
  for(let i=0;i<lv[1].length;i++){const rows=lv[e].flatMap((v,a)=>red(v,1)===i?[a]:[]);wcols.push(colsOf(e,rows,[]))}
  for(let t=2;t<=e;t++)for(const F of fibers[t])for(const i of F.slice(0,-1)){
   wcols.push(colsOf(e,lv[e].flatMap((v,a)=>red(v,t)===i?[a]:[]),lv[e].flatMap((v,a)=>red(v,t)===F.at(-1)?[a]:[])))
  }
 }
 function colsOf(e,plus,minus){const z=Array(n).fill(0n);for(const a of plus)for(let i=0;i<n;i++)z[i]=mod(z[i]+cols[offset[e]+a][i]);for(const a of minus)for(let i=0;i<n;i++)z[i]=mod(z[i]-cols[offset[e]+a][i]);return lv.flatMap((V,t)=>!t?[]:coords(z.slice(offset[t],offset[t]+V.length),t))}
 function ord(x){if(x===0n)return 99;let k=0;while(x%P===0n){k++;x/=P}return k}
 const T=wcols.map(v=>v.slice()), hist=[];for(let i=0;i<n;i++){let a=99,R,C;for(let r=i;r<n;r++)for(let c=i;c<n;c++){const k=ord(T[r][c]);if(k<a){a=k;R=r;C=c;if(a===b-1)break}if(a===b-1)break}if(a===99)throw Error("singular at precision");[T[i],T[R]]=[T[R],T[i]];for(const row of T)[row[i],row[C]]=[row[C],row[i]];const pp=P**BigInt(a),u=pw(T[i][i]/pp,(P-1n)*P**17n-1n);for(let r=i+1;r<n;r++){if(T[r][i]===0n)continue;const k=mod(T[r][i]/pp*u);for(let c=i;c<n;c++)T[r][c]=mod(T[r][c]-k*T[i][c])}hist[a]=(hist[a]||0)+1;}
 let L=0;for(let t=2;t<=b;t++)L+=(b-t+1)*lv[t-1].length;
 if(hist[b-1]!==b*(j+1)+j*L||hist[b]!==b*(p-j)+(p-1-j)*L||hist.length!==b+1)throw Error("restricted profile");
 return [p,b,j,n,L,hist[b-1],hist[b]];
}
const out=[[3,2,1],[3,3,1],[3,4,1],[5,2,1],[5,2,2],[5,3,3],[7,2,4]].map(v=>check(...v));console.log(JSON.stringify(out));
