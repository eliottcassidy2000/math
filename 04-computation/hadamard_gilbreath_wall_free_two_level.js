
const K=8192,S=100000,is=new Uint8Array(S),p=[];
for(let n=2;p.length<K+2;n++) if(!is[n]) {p.push(n);for(let j=n*n;j<S;j+=n)is[j]=1;}
const a=Int16Array.from(p.slice(2).map((x,i)=>(x-p[i+1])/2)),H=Math.max(...a),ar=a.slice(), rows=[Uint8Array.from(a,x=>x&63)];
for(let t=1;t<K;t++){let row=new Uint8Array(K-t);for(let i=0;i<K-t;i++){ar[i]=Math.abs(ar[i]-ar[i+1]);row[i]=ar[i]&63;}rows.push(row);}

function check(depth){
 const W=20, tag=new Int32Array(H+1),L=tag.slice(),R=tag.slice(), tmp=new Uint8Array(H+1);let step=0;
 let a0=new Uint8Array(K*W),a1=a0.slice(),a2=a0.slice(), l0=new Uint8Array(K),l1=l0.slice(),l2=l0.slice();
 let bits=0,bad=0,zeros=0;
 for(let i=0;i<K;i++)for(let z=(a[i]&3)||4;z<=a[i];z+=4)a1[i*W+l1[i]++]=z;
 for(let t=1;t<K;t++){
  for(let i=0;i<K-t;i++){
   const x=i*W,y=x+W,z=y+W;let n=0;++step;
   for(let j=0;j<l1[i];j++)for(let k=0;k<l1[i+1];k++){
    let d=Math.abs(a1[x+j]-a1[y+k]);if(tag[d]!==step){tag[d]=step;tmp[n++]=d;}
   }
   if(depth===2&&t>=2&&n>1){
    for(let j=0;j<l1[i];j++)L[a1[x+j]]=step;
    for(let j=0;j<l1[i+1];j++)R[a1[y+j]]=step;
    let left=n;
    all:for(let j=0;j<l0[i+1];j++)for(let k=0;k<l0[i];k++){
     let d=Math.abs(a0[x+k]-a0[y+j]);if(L[d]!==step)continue;
     for(let b=0;b<l0[i+2];b++){
      const e=Math.abs(a0[z+b]-a0[y+j]);if(R[e]!==step)continue;
      const f=Math.abs(d-e);if(tag[f]===step){tag[f]=-step;if(!--left)break all;}
     }
    }
    let w=0;for(let j=0;j<n;j++)if(tag[tmp[j]]===-step)tmp[w++]=tmp[j];n=w;
   }
   let seen=0;for(let j=0;j<n;j++){
    if((tmp[j]&1)!==(rows[t][i]&1))throw Error("parity"); // replay assertion, not used by filter
    seen|=1<<(tmp[j]&3);
   }
   const query=i>0&&!!(seen&(seen-1));if(query)bits++;
   const read=query?rows[t][i]&3:-1;
   let b=0,max=0,hasActual=false;
   for(let j=0;j<n;j++){
    const v=tmp[j];if(read>=0&&(v&3)!==read)continue;
    a2[x+b++]=v;max=Math.max(max,v);hasActual||=v===rows[t][i];
   }
   if(!hasActual||!b||b>=W)throw Error("support");
   l2[i]=b;if(i===0){bad+=Number(max>1);zeros+=Number(max===0);}
  }
  [a0,a1,a2]=[a1,a2,a0];[l0,l1,l2]=[l1,l2,l0];
 }
 return {depth,bits,bad,zeros};
}
const simple=check(1),diamond=check(2);
if(H!==36||p.at(-1)!==84053||simple.bad!==3235||simple.bits!==8397086||diamond.bad||diamond.bits!==23308||diamond.zeros!==4067)throw Error("census");
console.log(simple,diamond);
