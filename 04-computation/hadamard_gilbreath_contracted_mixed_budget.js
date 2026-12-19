
const K=8192,S=100000,is=new Uint8Array(S),p=[];
for(let n=2;p.length<K+2;n++) if(!is[n]) {p.push(n);for(let j=n*n;j<S;j+=n)is[j]=1;}
const a=Int16Array.from(p.slice(2).map((x,i)=>(x-p[i+1])/2)),H=Math.max(...a),ar=a.slice(), rows=[Uint8Array.from(a,x=>x&7)];
for(let t=1;t<K;t++){let row=new Uint8Array(K-t);for(let i=0;i<K-t;i++){ar[i]=Math.abs(ar[i]-ar[i+1]);row[i]=ar[i]&7;}rows.push(row);}
const INF=10000;
function forced(l,r,v,mask){let u=(l-r)&mask,w=(r-l)&mask;return u===w?0:u===v?1:-1;}
function replay(m,bits,skip){
 let A=new Int16Array(K).fill(INF), B=A.slice(), C=A.slice(), hits=0,need=[],fails=0, hist={};
 const mask=m-1;
 for(let t=K-1;t>=1;t--){
  const r=rows[t],s=rows[t-1],g=t>=2?rows[t-2]:null;
  A[0]=Math.min(A[0],(1-(r[0]&mask))>>bits);
  for(let i=0;i<r.length;i++){
   const z=A[i];if(z>=INF)continue;
   const v=r[i]&mask,l=s[i]&mask,u=s[i+1]&mask;
   if(skip&&g){
     const a=g[i]&mask,b=g[i+1]&mask,c=g[i+2]&mask;
     const f=forced(a,b,l,mask),e=forced(b,c,u,mask);
     if(f&&f===e){
      let left=v+c-a,right=v+a-c;
      if(!(left&mask)) C[i]=Math.min(C[i],z+(left>>bits)+Number(t===2&&c===0));
      if(!(right&mask)) C[i+2]=Math.min(C[i+2],z+(right>>bits)+Number(t===2&&a===0));
      hits++;continue;
     }
   }
   const x=v+u-l,y=v+l-u;
   if(!(x&mask))B[i]=Math.min(B[i],z+(x>>bits)+Number(t===1&&u===0));
   if(!(y&mask))B[i+1]=Math.min(B[i+1],z+(y>>bits)+Number(t===1&&l===0));
  }
  [A,B,C]=[B,C,A];C.fill(INF,0,r.length+2);
 }
 for(let i=0;i<K;i++){
  if((a[i]>>bits)>A[i])fails++;
  if(((H-(a[i]&mask))>>bits)>A[i]){need.push(i);hist[A[i]]=(hist[A[i]]??0)+1;}
 }
 return A;
}

const A=replay(8,3,true),N=a.findLastIndex((x,i)=>((H-(x&7))>>3)>A[i])+1;
const q=Int8Array.from(a,x=>(x-((x&7)||8))>>3),B=Int8Array.from(a,(x,i)=>((H-(x&7))>>3)>A[i]?A[i]-Number(!(x&7)):10);
const suffix=new Int16Array(N+1);for(let i=N-1;i>=0;i--)suffix[i]=suffix[i+1]+Number(B[i]<10);
const dp=new Int16Array(N+1).fill(9000),from=new Int16Array(N+1),budget=new Int8Array(N+1);dp[0]=0;
let best=suffix[0],end=0;
for(let l=0;l<N;l++){
 const rem=new Int16Array(20),Rq=new Int16Array(4),force=new Int16Array(4);let nbad=0;
 for(let r=l;r<N;r++){
  const P=q[r],Q=B[r]; nbad+=+(Q<10);
  for(let b=0;b<4;b++){
   if(Q<b)force[b]++;
   else {rem[5*b+P]++;Rq[b]+=P;}
  }
  let cost=nbad,B_,i;
  for(let b=0;b<4;b++){
   let n=Rq[b]-b,opt=force[b];
   for(let j=4;n>0&&j;j--){const ct=Math.min(rem[5*b+j],Math.ceil(n/j));n-=ct*j;opt+=ct;}
   if(opt<cost){cost=opt; B_=b;}
  }
  i=dp[l]+cost+1;
  if(i<dp[r+1]){dp[r+1]=i;from[r+1]=l;budget[r+1]=B_??-1;}
  if(i+suffix[r+1]<best){best=i+suffix[r+1];end=r+1;}
 }
}
let count=0,anchors=[],reads=Array.from({length:N-end},(_,i)=>end+i).filter(i=>B[i]<10);
for(let r=end;r>0;r=from[r]){
 const l=from[r],b=budget[r],f=[],eligible=[];anchors.push(p[r+1]);
 if(b<0){for(let i=l;i<r;i++)if(B[i]<10)f.push(i);}
 else{
  let ex=0;for(let i=l;i<r;i++){if(B[i]<b)f.push(i);else{ex+=q[i];eligible.push(i);}}
  for(const i of eligible.sort((i,j)=>q[j]-q[i]))if(ex>b){f.push(i);ex-=q[i];}
 }
 const read=new Set(f);let rem=0;
 for(let i=l;i<r;i++)if(!read.has(i))rem+=q[i];
 for(let i=l;i<r;i++)if(!read.has(i)&&B[i]<10&&rem>B[i])throw Error("uncertified bound");
 reads.push(...f);count++;
}
if(count!==9||reads.length!==48||best!==57||dp[N]!==58)throw Error("replay");
console.log({N,best,end,count,reads:reads.length,firstAnchors:anchors.slice(-8),dpEnd:dp[N]});
