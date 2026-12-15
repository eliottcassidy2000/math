/* Exact Connell–Dujella torsion check, optimal-completion census and general construction checks. */
function check(){
 const G=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a;};
 const R=(a,d=1n)=>{if(d<0n){a=-a;d=-d;}const g=G(a,d);return [a/g,d/g];};
 const a=(x,y)=>R(x[0]*y[1]+x[1]*y[0],x[1]*y[1]), n=x=>[-x[0],x[1]], s=(x,y)=>a(x,n(y)), m=(x,y)=>R(x[0]*y[0],x[1]*y[1]), q=(x,y)=>R(x[0]*y[1],x[1]*y[0]),eq=(x,y)=>x[0]===y[0]&&x[1]===y[1];
 const a4=-15745932530829089880n,a6=24028219957095969426339278400n;
 const P=(x,y,xd=1n,yd=1n)=>[R(4n*x,xd),m(R(4n),a(R(2n*y,yd),R(x,xd)))];
 const inv=(p)=>p&&[p[0],n(p[1])];
 const cp=(p)=>p?p.map(z=>z.map(String).join("/")).join(","):"O";
 function add(P,Q){
  if(!P)return Q;if(!Q)return P;
  const [x,y]=P,[u,v]=Q;
  if(eq(x,u)&&eq(y,n(v)))return null;
  const b=eq(x,u)?q(a(a(m(R(3n),m(x,x)),m(R(2n),x)),R(16n*a4)),m(R(2n),y)):q(s(y,v),s(x,u));
  const X=s(s(s(m(b,b),R(1n)),x),u),Y=s(m(b,s(x,X)),y);return [X,Y];
 }
 function lies(p){if(!p)return true;const [x,y]=p;return eq(m(y,y),a(a(a(m(m(x,x),x),m(x,x)),m(R(16n*a4),x)),R(64n*a6)));}
 const A=P(-4581539664n,2290769832n);
 const Bs=[P(-1236230160n,203972501847720n),P(2132310660n,12167787556920n),P(2452514160n,12747996298920n),P(9535415580n,860741285907000n)];
 for(let j=0;j<Bs.length;j++){
  const B=Bs[j],multiples=[null];for(let x=0;x<8;x++)multiples.push(add(multiples.at(-1),B));
  const points=[...multiples.slice(0,8),...multiples.slice(0,8).map(p=>add(A,p))];
  if(multiples[8]||!multiples[4]||add(A,A)||new Set(points.map(cp)).size!==16||!points.every(lies))continue;
  return {j,A:cp(A),B:cp(B),double:cp(multiples[2]),fourth:cp(multiples[4]),points:points.map(cp)};
 }
 throw Error("no torsion basis");
}
function solve(){
const add=(x,y)=>((x^y)&8)|((x+y)&7), es=[8,4,12];
const M=es.map(e=>{
 const a=[];for(let x=0;x<16;x++)if(x<add(x,e))a.push(x);
 const d=Array.from({length:128},()=>new Uint8Array(16));
 for(let m=0;m<128;m++)for(let g=0;g<16;g++){
   let count=0;
   for(let j=0;j<8;j++){
    const x=add(a[j],g),y=add(x,e),k=a.indexOf(Math.min(x,y));
    count+=((m>>j)^(m>>k)^Number(x>y))&1;
   }
   d[m][g]=count;
 }
 return {a,d};
});
let best=25,n=0,first=null,countBy={};const [A,B,C]=M.map(x=>x.d);
for(let i=0;i<128;i++)for(let j=0;j<128;j++){
 const S=A[i].map((u,g)=>u+B[j][g]);
 for(let k=0;k<128;k++){
  let d=0;for(let g=1;g<16;g++)d=Math.max(d,S[g]+C[k][g]);
  countBy[d]=(countBy[d]??0)+1;
  if(d<best){best=d;n=0;first=[i,j,k];}
  if(d===best)n++;
 }
}
return {best,n,first,countBy,profile:Array.from({length:16},(_,g)=>first.reduce((s,x,j)=>s+M[j].d[x][g],0)),reps:M.map(x=>x.a)};
}
function general(){
 const gcd=(a,b)=>b?gcd(b,a%b):a;
 const dot=(k,l)=>{let x=k&l,y=0;while(x){y^=1;x&=x-1;}return y;};
 const fixtures=[[2],[4],[2,8],[4,6],[2,2,2],[2,4,6],[2,2,2,2],[2,2,2,2,2]];
 return fixtures.map(ds=>{
  const r=ds.length,h=1<<r,N=ds.reduce((a,b)=>a*b,1), owner=Array(h).fill(0);
  function augment(e,seen){for(let s=1;s<h;s++){if(seen.has(s)||!dot(e,s))continue;seen.add(s);
    if(!owner[s]||augment(owner[s],seen)){owner[s]=e;return true;}}
   return false;}
  for(let e=1;e<h;e++)if(!augment(e,new Set()))throw Error("Hall");
  const coords=Array.from({length:N},(_,k)=>ds.map(d=>{const x=k%d;k=(k/d)|0;return x;}));
  let worst=0;for(const g of coords){
   let twice=0,cor=1;
   for(let i=0;i<r;i++)cor*=2-4*Math.min(g[i],ds[i]-g[i])/ds[i];
   for(let s=1;s<h;s++)for(const x of coords){
    let b=0,c=0;for(let i=0;i<r;i++)if((s>>i)&1){
     b^=Number(x[i]>=ds[i]/2);c^=Number((x[i]+g[i])%ds[i]>=ds[i]/2);}
    twice+=b^c;
   }
   if(Math.abs(twice/2-N*(h-cor)/4)>1e-6)throw Error("formula");
   worst=Math.max(worst,twice/2);
  }
  if(worst!==N*h/4)throw Error("minimax");
  return {ds,N,worst};
 });
}
console.log(JSON.stringify({torsion:check(),completion:solve(),tests:general()},null,2));
