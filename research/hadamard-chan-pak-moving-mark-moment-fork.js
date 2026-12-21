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
function moments(a, maxK) {
 const n=a.length,N=1<<n;
 const rows=[];
 for(let type=0;type<4;type++){
  const e=Array.from({length:N},()=>new Float64Array(n)), s=Array.from({length:N},()=>new Float64Array(n)),h=new Float64Array(N);h[0]=1;
  const arc=(x,y)=>a[x][y]||(y===0&&(type&1))||(x===0&&(type&2));
  for(let m=1;m<N;m++)for(let x=0;x<n;x++)if(m>>x&1){let z=m^(1<<x);if(!z)e[m][x]=s[m][x]=1;else for(let y=0;y<n;y++)if(z>>y&1){if(arc(y,x))e[m][x]+=e[z][y];if(arc(x,y))s[m][x]+=s[z][y];}h[m]+=e[m][x];}
  const d=[new Float64Array(N)];d[0][0]=1;
  for(let b=1;b<=maxK;b++){const v=new Float64Array(N);for(let m=0;m<N;m++)for(let z=m;;z=(z-1)&m){v[m]+=h[z]*d[b-1][m^z];if(!z)break;}d.push(v);}
  rows.push(d.map((v,b)=>{let E=0,S=0;if(b)for(let z=N-1;z;z=(z-1)&(N-1)){E+=b*e[z][0]*d[b-1][(N-1)^z];S+=b*s[z][0]*d[b-1][(N-1)^z];}return [v[N-1],E,S,v[N-2]];}));
 }
 return rows[0].map(([h,e,s,p],b)=>[h,rows[1][b][0],rows[2][b][0],rows[3][b][0],e,s,p]);
}
function fixed([h,i,o,w,e,s,p],b,rev,prevP){
 return rev?[b*h+i-e,(b+1)*i-b*p,b*o+w,(b+1)*w,(b-1)*e+b*p,b*s-b*prevP,b*p]:
 [b*h,(b+1)*i,b*o,(b+1)*w,(b-1)*e,b*s,b*p];
}
function moving([h,i,o,w,e,s,p],b,rev,prev,next){
 return rev?[b*h+i-e,b*h+i,b*next-o,b*next,b*h-e,b*prev+s,h]:
 [b*h,b*h,b*next,b*next,b*h,b*prev,h];
}
function audit(){let k=0;for(let n=2;n<=5;n++)for(let mask=0;mask<1<<(n*(n-1)/2);mask++){
 const a=board(n,mask),r=moments(a,4);
 for(const rev of [false,true]){
 const B=extend(a,false,rev),q=[n,...a.map((_,i)=>i)],relabel=B.map((_,i)=>q.map(y=>B[q[i]][y])),u=moments(B,3),v=moments(relabel,3);
 for(let b=1;b<=3;b++){assert(String(u[b])===String(fixed(r[b],b,rev,r[b-1][6])));assert(String(v[b])===String(moving(r[b],b,rev,r[b-1][0],r[b+1][0])));k+=2;}
 }}return k;}

console.log(audit());
