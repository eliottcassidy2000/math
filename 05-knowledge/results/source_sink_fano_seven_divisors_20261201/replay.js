
const assert=(b,s)=>{if(!b)throw Error(s)};
function stats(a){
 const n=a.length,R=1<<n,d=new Float64Array(n*R),h=Array(R).fill(0);h[0]=1;
 let o=a.map(r=>r.reduce((b,u,i)=>b|(u<<i),0));
 for(let k=0;k<n;k++)d[(1<<k)*n+k]=1;
 for(let s=1;s<R;s++)for(let q=s;q;){let x=q&-q,i=31-Math.clz32(x);q-=x;let v=d[s*n+i];h[s]+=v;
 if(v)for(let k=o[i]&~s;k;){let y=k&-k;k-=y;d[(s|y)*n+31-Math.clz32(y)]+=v;}}
 return [h[R-1],h.reduce((sum,x,i)=>sum+x*h[(R-1)^i],0)];
}
function fano(m){
 const a=Array.from({length:7},()=>Array(7).fill(0));
 for(let j=0;j<7;j++){
  const p=[1,2,4].map(x=>(x+j)%7);
  for(let k=0;k<3;k++){
    let u=p[k],v=p[(k+1)%3]; if(m>>j&1)[u,v]=[v,u];
    a[u][v]=1;
  }
 }
 return a;
}
const hist={};for(let m=0;m<128;m++){const [h,f]=stats(fano(m));const k=h+":"+f;hist[k]=(hist[k]||0)+1;}

function cycleStats(a){
 let c={3:0,5:0,7:0},tri=[];
 for(let m=1;m<128;m++){
  let X=a.map((_,i)=>i).filter(i=>m>>i&1),n=X.length;
  if(!(n in c))continue;
  function rec(P,R){
    if(!R.length){if(a[P[P.length-1]][P[0]]){c[n]++;if(n===3)tri.push(m);}return;}
    for(const j of R)if(a[P[P.length-1]][j])rec(P.concat(j),R.filter(i=>i!==j));
  }rec([X[0]],X.slice(1));
 }
 let d=0;for(let i=0;i<tri.length;i++)for(let j=i+1;j<tri.length;j++)if(!(tri[i]&tri[j]))d++;
 return [c[3],c[5],c[7],d];
}
const star=Array.from({length:7},(_,p)=>Array.from({length:7},(_,i)=>i).filter(i=>[1,2,4].some(x=>(x+i)%7===p)).reduce((s,i)=>s|1<<i,0));
const Hamming=new Set([0]); for(const u of star)for(const v of [...Hamming])Hamming.add(u^v);
assert(Hamming.size===16,"Fano code dimension");
const weights={};for(const m of Hamming){const w=m.toString(2).replaceAll("0","").length;weights[w]=(weights[w]||0)+1;}
assert(JSON.stringify(weights)==='{"0":1,"3":7,"4":7,"7":1}',"code enumerator");
function caps(T,wrap=false){
 const n=T.length, a=Array.from({length:n+2},()=>Array(n+2).fill(0));
 for(let i=0;i<n;i++)for(let j=0;j<n;j++)a[i+1][j+1]=T[i][j];
 for(let i=1;i<=n;i++){a[0][i]=1;a[i][n+1]=1;}
 a[wrap?n+1:0][wrap?0:n+1]=1;
 return a;
}
for(let m=0;m<128;m++){
 const a=fano(m),high=Hamming.has(m);
 const [h,f]=stats(a);
 assert([h,f].join()===(high?"189,2016":"171,1980"),"Hamming readout");
 assert(cycleStats(a).join()===(high?"14,42,24,7":"14,36,15,10"),"cycle profile");
 assert(stats(caps(a,true))[0]===h+f,"closing seam");
 assert(stats(caps(a)).join()===[h,4*f].join(),"neutral caps");
 const lo=h+6*f;
 assert(lo%7===(high?0:4),"Fano divisibility");
 assert((h+24*f)%7===0,"neutral caps change future readout");
}
function board(n,R){
 const a=Array.from({length:n},()=>Array(n).fill(0));
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)a[i][j]=1;
 for(const [i,j] of R){a[i][j]=1;a[j][i]=0;}
 return a;
}
const T=board(7,[[2,0],[3,1],[4,0],[4,2],[6,0],[6,1]]);
for(const use of [[0,1,4,5,6],[0,1,2,3,4,5,6]]){
 const ix=use.concat(Array(5).fill(5)),a=ix.map((i,x)=>ix.map((j,y)=>i===j?+(x<y):T[i][j]));
 assert(stats(a)[0]===(use.length===5?385:2695),"exact p^2qr extension");
}
assert(385===5*7*11&&2695===5*7**2*11,"factorization");
const proper=[];for(let a=0;a<3;a++)for(let b=0;b<2;b++)for(let c=0;c<2;c++)
 if(!(a===0&&b===0&&c===0)&&!(a===2&&b===1&&c===1))proper.push([a,b,c]);
const supp=([a,b,c])=>4*+(a>0)+2*b+c, parity2=([a,b,c])=>4*(a%2)+2*b+c;
const sums=C=>Array.from({length:8},(_,u)=>proper.filter(x=>C(x)===u).length).join();
assert(sums(supp)==="0,1,1,1,2,2,2,1","Fano support");
assert(sums(parity2)==="1,2,2,1,1,1,1,1","Fano parity");
assert(proper.every(([a,b,c])=>parity2([2-a,1-b,1-c])===(parity2([a,b,c])^3)),"involutive complement");
console.log("128 Fano orientations: two cycle profiles and the 16-word Hamming code. Neutral caps, feedback, 385 -> 2695, and both divisor projections: OK.");

for(let n=1;n<=5;n++){
 const m=(n-1)*(n-2)/2;
 for(let b=0;b<2**m;b++){
  const a=board(n,[]);let k=0;
  for(let i=0;i<n;i++)for(let j=i+2;j<n;j++,k++)if(b>>k&1){a[i][j]=0;a[j][i]=1;}
  const [h,f]=stats(a);
  assert(f!==6*h,"no source-sink sevenfold feedback");
 }
}
const lines=Array.from({length:7},(_,i)=>[1,2,4].map(x=>(x+i)%7));
const key=a=>a.slice().sort((x,y)=>x-y).join();
const lineSet=new Set(lines.map(key)), auto=[];
function perm(P,R){
 if(!R.length){if(lines.every(l=>lineSet.has(key(l.map(x=>P[x])))))auto.push(P);return;}
 for(const x of R)perm(P.concat(x),R.filter(y=>y!==x));
}
perm([],Array.from({length:7},(_,i)=>i));
assert(auto.length===168,"Fano automorphisms");
for(const seed of [0,1]){
 const T=fano(seed),masks=new Set();
 for(const a of auto)for(const b of [0,1]){
  let mask=0;for(let i=0;i<7;i++){let [u,v]=lines[i];if(T[a[u]][a[v]]===b)mask|=1<<i;}
  masks.add(mask);
 }
 assert(masks.size===(seed?112:16)&&[...masks].every(m=>Hamming.has(m)===!seed),"Fano orbit labels");
}
console.log("Single end-feedback cannot multiply by seven on small payloads; both Fano orbit controls passed.");
