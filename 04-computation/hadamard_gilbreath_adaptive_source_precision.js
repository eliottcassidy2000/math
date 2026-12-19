
const K=8192,S=100000,is=new Uint8Array(S),p=[];
for(let n=2;p.length<K+2;n++) if(!is[n]) {p.push(n);for(let j=n*n;j<S;j+=n)is[j]=1;}
const a=Int16Array.from(p.slice(2).map((x,i)=>(x-p[i+1])/2)),H=Math.max(...a),ar=a.slice(), rows=[Uint8Array.from(a,x=>x&63)];
for(let t=1;t<132;t++){let row=new Uint8Array(K-t);for(let i=0;i<K-t;i++){ar[i]=Math.abs(ar[i]-ar[i+1]);row[i]=ar[i]&63;}rows.push(row);}


function pass(d,m,capOnly,srcM=m,mode=0){
 const W=20,R=d+1,rowsV=Array.from({length:R},()=>new Uint8Array(K*W)),n=rowsV.map(()=>new Uint8Array(K)),lo=rowsV.map(()=>new Int32Array(K)),hi=lo.map(()=>new Int32Array(K));
 function put(row,i,v){rowsV[row][i*W+n[row][i]++]=v;if(v<32)lo[row][i]|=1<<v;else hi[row][i]|=1<<(v-32);}
 let sbits=0;
 for(let i=0;i<K;i++){
  const cm=Math.min(H,2**Math.ceil(Math.log2(a[i]))),cl=Math.ceil(Math.log2(cm)),M=typeof srcM==="number"?srcM:srcM[cl]; 
  let v=[];for(let z=(a[i]&1)||2;z<=cm;z+=2)v.push(z);
  let unread=M-2;
  while(unread){let best=0,score=0;
   for(let b=2;b<M;b<<=1)if(unread&b){
    const o=v.filter(x=>x&b).length,sc=Math.min(o,v.length-o);
    if(sc>score){score=sc;best=b;}
   }
   if(!best)break;unread^=best;sbits++;v=v.filter(z=>(z&best)===(a[i]&best));
  }
  for(const z of v)put(0,i,z);
 }
 const wave=Array.from({length:d+1},()=>new Uint8Array(d+1)),mark=new Int32Array(H+1),out=new Uint8Array(H+1);
 let stamp=0,bits=0,last=0,bad=0,first=0;
 for(let t=1;t<rows.length;t++){
   let apex=t%R,mid=(t-1)%R,k=Math.min(t,d),base=(t-k)%R,rowMax=0;
   for(let i=0;i<K-t;i++){
     let len=0;
     for(let j=0;j<n[mid][i];j++)for(let b=0;b<n[mid][i+1];b++){
      let z=Math.abs(rowsV[mid][i*W+j]-rowsV[mid][(i+1)*W+b]);
      if(mark[z]===stamp+1)continue;mark[z]=stamp+1;out[len++]=z;
     }
     ++stamp;
     if(len>1&&k>1){
       let left=len;
       function go(j){
         const pos=i+j;
         again:for(let u=0;u<n[base][pos];u++){
          let z=rowsV[base][pos*W+u];wave[j][0]=z;
          for(let f=1;f<=j;f++){
           z=Math.abs(wave[j-1][f-1]-z);wave[j][f]=z;if(f===k)break;
           const r=(base+f)%R,b=pos-f;if(!(z<32?lo[r][b]&(1<<z):hi[r][b]&(1<<(z-32))))continue again;
          }
          if(j===k){if(mark[z]===stamp){mark[z]=-stamp;if(!--left)return true;}}
          else if(go(j+1))return true;
         }
         return false;
       }
       go(0);let v=0;for(let j=0;j<len;j++)if(mark[out[j]]===-stamp)out[v++]=out[j];len=v;
     }
     const real=rows[t][i];
     if(i>0){
       let unread=m-2;
       while(unread){
         let best=0,score=-1;
         for(let b=2;b<m;b<<=1)if(unread&b){
          let ones=0;for(let j=0;j<len;j++)if(out[j]&b)ones++;
          const s=Math.min(ones,len-ones);
          if(s&&(mode===0?!best:s>score)){score=s;best=b;}
         }
         if(!best)break;
         bits++;last=t;unread^=best;
         let z=0;for(let j=0;j<len;j++)if((out[j]&best)===(real&best))out[z++]=out[j];len=z;
       }
     }
     n[apex][i]=0;lo[apex][i]=0;hi[apex][i]=0;
     let mx=0,has=false;for(let j=0;j<len;j++){const z=out[j];put(apex,i,z);mx=Math.max(mx,z);has||=z===real;}
     if(!has||len>=W)throw Error([d,m,capOnly,t,i]);
     rowMax=Math.max(rowMax,mx);if(!i&&mx>1){bad++;if(!first)first=t;}
   }
   if(rowMax<=1)return {d,m,capOnly,srcM,mode,total:bits+sbits,sbits,bits,last,bad,first,reset:t};
 }
 return {d,m,capOnly,srcM,mode,total:bits+sbits,sbits,bits,last,bad,first,reset:null};
}


for(const [depth,maxMod,source,sbits,bits,last] of [
 [6,8,[2,2,8,8,8,8,8],9829,3900,45],
 [6,16,[2,2,8,8,16,16,16],11254,323,23],
 [10,16,2,0,15833,33]]){
 const r=pass(depth,maxMod,3,source,1);
 if(r.sbits!==sbits||r.bits!==bits||r.last!==last||r.bad||r.reset!==64)throw Error(JSON.stringify(r));console.log(r);
}