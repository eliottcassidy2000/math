
const K=8192,S=100000,is=new Uint8Array(S),p=[];
for(let n=2;p.length<K+2;n++) if(!is[n]) {p.push(n);for(let j=n*n;j<S;j+=n)is[j]=1;}
const a=Int16Array.from(p.slice(2).map((x,i)=>(x-p[i+1])/2)),H=Math.max(...a),ar=a.slice(), rows=[Uint8Array.from(a,x=>x&63)];
for(let t=1;t<132;t++){let row=new Uint8Array(K-t);for(let i=0;i<K-t;i++){ar[i]=Math.abs(ar[i]-ar[i+1]);row[i]=ar[i]&63;}rows.push(row);}


function pass(d,m,capOnly){
 const W=20,R=d+1,rowsV=Array.from({length:R},()=>new Uint8Array(K*W)),n=rowsV.map(()=>new Uint8Array(K)),lo=rowsV.map(()=>new Int32Array(K)),hi=lo.map(()=>new Int32Array(K));
 function put(row,i,v){rowsV[row][i*W+n[row][i]++]=v;if(v<32)lo[row][i]|=1<<v;else hi[row][i]|=1<<(v-32);}
 for(let i=0;i<K;i++)for(let z=(a[i]&(m-1))||m;z<=(capOnly===true?H:capOnly===2?Math.min(H, 4*Math.ceil(a[i]/4)):capOnly===3?Math.min(H,2**Math.ceil(Math.log2(a[i]))):capOnly===4?Math.min(H,8*Math.ceil(a[i]/8)):a[i]);z+=m)put(0,i,z);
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
     if(i>0)for(let b=2;b<m;b<<=1){
       const z=out[0]&b;let split=false;
       for(let j=1;j<len;j++)if((out[j]&b)!==z){split=true;break;}
       if(split){bits++;last=t;let v=0;for(let j=0;j<len;j++)if((out[j]&b)===(real&b))out[v++]=out[j];len=v;}
     }
     n[apex][i]=0;lo[apex][i]=0;hi[apex][i]=0;
     let mx=0,has=false;for(let j=0;j<len;j++){const z=out[j];put(apex,i,z);mx=Math.max(mx,z);has||=z===real;}
     if(!has||len>=W)throw Error([d,m,capOnly,t,i]);
     rowMax=Math.max(rowMax,mx);if(!i&&mx>1){bad++;if(!first)first=t;}
   }
   if(rowMax<=1)return {d,m,capOnly,bits,last,bad,first,reset:t};
 }
 return {d,m,capOnly,bits,last,bad,first,reset:null};
}
const expected=[[2,4,false,23308,61],[3,4,false,15377,60],[6,4,false,11244,55],[10,4,false,10774,55],[6,4,3,14775,60],[6,8,3,3900,45]];
for(const [d,m,c,bits,last] of expected){
 const r=pass(d,m,c);
 if(r.bits!==bits||r.last!==last||r.bad||r.reset!==64||H!==36||p.at(-1)!==84053)throw Error(JSON.stringify(r));
 console.log(r);
}
