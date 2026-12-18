const N=31, A=Array.from({length:5},(_,i)=>2**i);
const pm=(u)=>u.map((x,i)=>[x,u.slice(0,i).concat(u.slice(i+1))]).flatMap(([x,v])=>v.length?pm(v).map(y=>[x,...y]):[[x]]);
const O=pm(A.slice(1)).map(p=>[1,...p]);
const canon=x=>Math.min(x,N-x);
const ex=[];for(let u=1;u<=15;u++)if(!ex.some(v=>A.some(a=>canon(v*a%N)===u)))ex.push(u);
const cyc=(v,p,t)=>{const z=[];for(const x of p){z.push(t);t=(t+v*x)%N;}return z;};
const cycles=v=>O.flatMap(p=>Array.from({length:N},(_,j)=>cyc(v,p,j)));
const T=ex.map(cycles),X=T[0].filter((_,i)=>i%N===0),Y=T[1],Z=T[2];
const vm=a=>a.reduce((s,x)=>s|(1<<x),0);
const e=a=>a.map((x,j)=>[x,a[(j+1)%5]]);
const es=T.map(u=>u.map(e));
const zms=Z.map(vm);
const G=new Uint32Array(N),NN=new Uint32Array(N);const bit=x=>(1<<x)>>>0;const idx=b=>31-Math.clz32(b);
function add(s){for(const [u,v] of s){G[u]|=bit(v);G[v]|=bit(u);}}
function del(s){for(const [u,v] of s){G[u]^=bit(v);G[v]^=bit(u);}}
function ways(K,r){
 if(!r)return 1;let u=-1,v=-1,c=0,min=100;
 for(const [a,b] of K)if(G[a]&bit(b)){const h=G[a]&G[b];let k=0; for(let s=h;s;s&=s-1)k++;
 if(!k)return 0;if(k<min){min=k;u=a;v=b;c=h;if(k===1)break;}}
 let count=0;
 while(c){const b=c&-c;c^=b;const w=idx(b);const D=[[u,v],[u,w],[v,w]];
 del(D);count+=ways(K,r-1);add(D);}
 return count;
}
const count=[],hist={},vertices={};let first=null;
for(let i=0;i<X.length;i++){let subtotal=0;const x=X[i],s0=es[0][i*N],xm=vm(x);add(s0);
 for(let j=0;j<Y.length;j++){const y=Y[j],ym=vm(y),s1=es[1][j];add(s1);
  for(let k=0;k<Z.length;k++){const zm=zms[k];if(!(xm&ym)&&(!(xm&zm)||!(ym&zm)))continue;
   if(!(xm&zm)&&!(ym&zm))continue;
   const s2=es[2][k];add(s2);
   // Most unions already have an edge with no common neighbour.
   let ok=true;
   for(const S of [s0,s1,s2]){if(S.some(([u,v])=>!(G[u]&G[v]))){ok=false;break;}}
   if(ok){const z=ways([...s0,...s1,...s2],5);if(z){if(!first)first=[x,y,Z[k]];subtotal+=z;hist[z]=(hist[z]||0)+1;let v=0;for(let m=xm|ym|zm;m;m&=m-1)v++;vertices[v]=(vertices[v]||0)+1;}}
   del(s2);
  }del(s1);
 }del(s0);count.push(subtotal);}
const total=count.reduce((a,b)=>a+b,0); if(total!==2000||hist[1]!==2000||vertices[7]!==10||vertices[8]!==1110||vertices[9]!==880)throw Error('unexpected census');
console.log({ex,count,total,hist,vertices,first});