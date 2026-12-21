function board(n, mask) {
  const a = Array.from({length:n},()=>Array(n).fill(0));
  let j=0;
  for(let x=0;x<n;x++) for(let y=x+1;y<n;y++,j++)
    a[x][y]=1-(a[y][x]=(mask>>j)&1);
  return a;
}
function register(a) {
  const n=a.length;
  let h=0,i=0,o=0,w=0,e=0,s=0,p=0;
  function visit(v,left,first,bad) {
    if(!left) {
      h+=bad===0; i+=(bad&~1)===0; o+=(bad&~2)===0;
      w+=(bad&~3)===0; e+=v===0 && bad===0;
      s+=first===0 && bad===0; p+=v===0 && (bad&~1)===0;
      return;
    }
    for(let u=0;u<n;u++)if(left&(1<<u))
      visit(u,left^(1<<u),first,bad|(a[v][u]?0:u===0?1:v===0?2:4));
  }
  for(let v=0;v<n;v++)visit(v,((1<<n)-1)^(1<<v),v,0);
  return [h,i,o,w,e,s,p];
}
function extend(a, left, reverse) {
  if(left) return extend(a[0].map((_,i)=>a.map(r=>r[i])),false,reverse)
      .map((_,i,b)=>b.map(r=>r[i]));
  return [...a.map((r,i)=>[...r,i===0&&reverse?0:1]),
          a.map((_,i)=>i===0&&reverse?1:0).concat(0)];
}
function step([h,i,o,w,e,s,p],left,b){
  if(left) {
    const [H,O,I,W,S,E,P]=step([h,o,i,w,s,e,p],false,b);
    return [H,I,O,W,E,S,P];
  }
  return b?[h+i-e,2*i-p,o+w,2*w,p,s,p]:[h,2*i,o,2*w,0,s,p];
}
function assert(ok){if(!ok)throw Error("verification failed");}
function run(){
  const twin=[2435,2437].map(x=>board(6,x));
  assert(JSON.stringify(twin.map(register))===JSON.stringify(
    [[41,78,57,120,6,9,15],[43,78,57,120,6,9,15]]));
  let tests=0;
  for(let n=2;n<=5;n++)for(let z=0;z<1<<(n*(n-1)/2);z++){
    const a=board(n,z),v=register(a);
    for(const l of [false,true])for(const b of [false,true]){
      assert(String(step(v,l,b))===String(register(extend(a,l,b))));tests++;
    }
  }
  return {tests,twins:twin.map(register)};
}
function table(a) {
 const m=a.length,N=1<<m,p=N-1,en=Array.from({length:N},()=>new Int32Array(m)),st=Array.from({length:N},()=>new Int32Array(m)),C=Array.from({length:m},()=>new Int32Array(m));
 for(let k=1;k<N;k++)for(let x=0;x<m;x++)if(k>>x&1){
   let z=k^(1<<x); if(!z){en[k][x]=st[k][x]=1;continue;}
   for(let y=0;y<m;y++)if(z>>y&1){if(a[y][x])en[k][x]+=en[z][y];else st[k][x]+=st[z][y];}
 }
 for(let k=1;k<p;k++)for(let x=0;x<m;x++)if(k>>x&1)
   for(let y=0;y<m;y++)if(!(k>>y&1))C[x][y]+=en[k][x]*st[p^k][y];
 let P=en[p].reduce((x,y)=>x+y,0),W=2*P+C.reduce((x,r)=>x+r.reduce((a,b)=>a+b,0),0),L=C.map(r=>r.reduce((a,b)=>a+b,0)),R=L.map((_,y)=>C.reduce((t,r)=>t+r[y],0));
 let F=[];
 for(let k=0;k<N;k++){let E=0,S=0,I=P,O=P,H=0;for(let x=0;x<m;x++)if(k>>x&1){E+=en[p][x];O+=L[x];for(let y=0;y<m;y++)if(!(k>>y&1))H+=C[x][y];}else{S+=st[p][x];I+=R[x];}
 F.push([H+E+S,I+S,O+E,W,E,S,P]);}
 return F;
}
function search(m){
const n=m+1, size=1<<(m*(m-1)/2), reps=[], covered=new Uint8Array(size);
const perms=[];function pp(a,u){if(a.length===m){perms.push(a);return;}for(let i=0;i<m;i++)if(!(u>>i&1))pp(a.concat(i),u|1<<i);}pp([],0);
for(let b=0;b<size;b++)if(!covered[b]){
 const a=board(m,b);reps.push(b);
 for(const perm of perms){let v=0,k=0;for(let i=0;i<m;i++)for(let j=i+1;j<m;j++,k++)v|=a[perm[j]][perm[i]]<<k;covered[v]=1;}
}
let classes=new Map();
for(const b of reps){const F=table(board(m,b));for(let s=0;s<1<<m;s++){
 const t=s+(b<<m), [h,...rest]=F[s], key=String(rest);
 if(!classes.has(key))classes.set(key,new Map());classes.get(key).set(h,t);
}}
let runs={},max=0,witness;for(const [rest,C] of classes){
 for(const [h] of C)if(!C.has(h-2)){let i=0,A=[];while(C.has(h+2*i))A.push([h+2*i,C.get(h+2*i++)]);runs[i]=(runs[i]||0)+1;if(i>max){max=i;witness={A,rest};}}
}
return {reps:reps.length,classes:classes.size,witness,runs,m};}
function join(a,b){
 const n=a.length,m=b.length, N=n+m-1;
 return Array.from({length:N},(_,x)=>Array.from({length:N},(_,y)=>x<n&&y<n?a[x][y]:(x===0||x>=n)&&(y===0||y>=n)?b[x?x-n+1:0][y?y-n+1:0]:+(x<n)));
}
function serial([h,i,o,w,e,s,p],[H,I,O,W,E,S,P]){
 const f=(a,b,c,d,e,f,g,h)=>P*(a-c)+p*(b-d)+c*d+(e-p)*(f-P);
 return [f(h,H,e,S,i,O),f(i,I,p,S,i,W),f(o,O,e,P,w,O),w*W,p*E,s*P,p*P];
}
function test(){let k=0;for(let n=2;n<=4;n++)for(let m=2;m<=4;m++)
 for(let a=0;a<1<<(n*(n-1)/2);a++)for(let b=0;b<1<<(m*(m-1)/2);b++){
 const A=board(n,a),B=board(m,b);assert(String(register(join(A,B)))===String(serial(register(A),register(B))));k++;}
 const A=board(6,2435),B=board(6,2437);
 return {k,bank:[serial(register(A),register(A)),serial(register(A),register(B)),serial(register(B),register(A)),serial(register(B),register(B))]};
}

console.log(search(7)); console.log(test());console.log([1195070,727357].map(m=>register(board(8,m))));
