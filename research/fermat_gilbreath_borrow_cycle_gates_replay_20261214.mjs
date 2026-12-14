function scan(P,M,r,K=P){
 const N=P*(2*M+1), lim=Math.ceil((N+1)*(Math.log(N+1)+Math.log(Math.log(N+1))+1)),z=new Uint8Array((lim>>1)+1),a=[];
 for(let p=3;p*p<=lim;p+=2)if(!z[p>>1])for(let j=p*p;j<=lim;j+=2*p)z[j>>1]=1;
 let lastPrime=0;for(let p=3;p<=lim&&a.length<N;p+=2)if(!z[p>>1]){a.push((p>>1)&1);lastPrime=p;}
 if(a.length!==N)throw Error("short prime tape");
 const hm=(1n<<BigInt(M))-1n,proj=(1n<<BigInt(K))-1n;
 const B=Array.from({length:M+2},()=>Array(M).fill(0n));
 for(let y=0;y<P;y++){
  let x=0n;for(let t=0;t<=2*M;t++){
   x=((x<<1n)|BigInt(a[t*P+y]))&hm;
   if(t>=M-1){let v=x;for(let j=1;j<M;j*=2)v=(v^(v<<BigInt(j)))&hm;
    const w=t-(M-1),ym=1n<<BigInt(P-1-y);
    for(let pos=0;pos<M&&v;pos++,v>>=1n)if(v&1n)B[w][pos]|=ym;
   }
  }
 }

 const one=new Set([0n]);for(let d=0;d<=r;d++)for(let j=0;j<P;j++){
  let x=0n,z=0n;for(let a=0;a<K;a++)if(((((a-d)&(P-1))&j)===j)){const b=1n<<BigInt(a);x|=b;if(a>=d&&a<r)z|=b;}
  one.add(x);one.add(z);
 }
 const two=new Set(one);
 const q=[...one];for(let i=0;i<q.length;i++)for(let j=0;j<i;j++)two.add(q[i]^q[j]);
 let min=3*M,minP=null,nCases=0;
 const mlo=(1n<<BigInt(r))-1n;
 for(let s=0;s<P;s++){
   const sh=BigInt(s),un=BigInt(P-s), take=(1n<<sh)-1n;
   const h=(~mlo)&take&proj,l=mlo&(~take)&proj,mid=proj^h^l;
   const rot=x=>((x<<sh)|(x>>un));
   for(let w=1;w<=M;w++){
    let takeA=-1e9,skipA=0,takeB=0,skipB=-1e9;
    let a=0,b=0;
    for(let k=0;k<M;k++){
     const v=(rot(B[w+1][k])&h)|(rot(B[w][k])&mid)|(rot(B[w-1][k])&l);
     const cost=v?(one.has(v)?1:two.has(v)?2:3):0;
     if(k&1)b+=cost;else a+=cost;
     if(k===0){takeB=cost;continue;}
     [takeA,skipA]=[skipA+cost,Math.max(skipA,takeA)];
     [takeB,skipB]=[skipB+cost,Math.max(skipB,takeB)];
    }
    const cost=Math.max(takeA,skipA,skipB);
    if(cost<Math.max(a,b))throw Error("cycle packing failure");
    if(cost<min){min=cost;minP={s,w,even:a,odd:b};}
    nCases++;
   }
 }
 return {P,M,r,K,N,lastPrime,one:one.size,two:two.size,min,minP,nCases,toll:min-r-1,wallGap:2*(min-r+1)};
}
function scanUnborrowed(P,M,r,usePair){
 const N=P*(2*M+1), lim=Math.ceil((N+1)*(Math.log(N+1)+Math.log(Math.log(N+1))+1)),z=new Uint8Array((lim>>1)+1),a=[];
 for(let p=3;p*p<=lim;p+=2)if(!z[p>>1])for(let j=p*p;j<=lim;j+=2*p)z[j>>1]=1;
 let lastPrime=0;for(let p=3;p<=lim&&a.length<N;p+=2)if(!z[p>>1]){a.push((p>>1)&1);lastPrime=p;}
 if(a.length!==N)throw Error("short prime tape");
 const hm=(1n<<BigInt(M))-1n,pl=(1n<<BigInt(P))-1n;
 const B=Array.from({length:M+2},()=>Array(M).fill(0n));
 for(let y=0;y<P;y++){
  let x=0n;for(let t=0;t<=2*M;t++){
   x=((x<<1n)|BigInt(a[t*P+y]))&hm;
   if(t>=M-1){let v=x;for(let j=1;j<M;j*=2)v=(v^(v<<BigInt(j)))&hm;
    const w=t-(M-1),ym=1n<<BigInt(P-1-y);
    for(let pos=0;pos<M&&v;pos++,v>>=1n)if(v&1n)B[w][pos]|=ym;
   }
  }
 }
 const one=new Set([0n]);for(let d=0;d<=r;d++)for(let j=0;j<P;j++){
  let x=0n;for(let t=r;t<P;t++)if(((t-d)&j)===j)x|=1n<<BigInt(t-r);
  one.add(x);
 }
 const two=new Set(one);
 if(usePair){const q=[...one];for(let i=0;i<q.length;i++)for(let j=0;j<i;j++)two.add(q[i]^q[j]);}
 let min=M*3,minP=null,bmin=M,bmax0=0, choiceCount=0;
 for(let s=0;s<P;s++){
   const sh=BigInt(s), un=BigInt(P-s), take=(1n<<sh)-1n, rs=BigInt(r);
   for(let w=0;w<=M;w++){
    let cost=0,n0=0,n1=0,n2=0,n3=0;
    for(let k=0;k<M;k++){
     const A=B[w+1][k],C=B[w][k];
     const T1=((A<<sh)|(A>>un))&take,T2=(((C<<sh)|(C>>un))&pl)&~take;
     const v=(T1|T2)>>rs;
     if(!v)n0++;else if(one.has(v)){cost++;n1++;}else if(!usePair||two.has(v)){cost+=2;n2++;}else{cost+=3;n3++;}
    }
    if(cost<min){min=cost;minP={s,w,n0,n1,n2,n3};}if(M-n0<bmin)bmin=M-n0;bmax0=Math.max(bmax0,n0);choiceCount++;
   }
 }
 return {P,M,r,N,lastPrime,one:one.size,two:two.size,min,minP,bmin,choiceCount,toll:min-r-1,wallGap:2*(min-r+1)};
}
function pulseFixtures(){
const h=(a,b)=>(a&b)===a;let n=0;
for(const P of [4,8,16])for(const M of [2,4,8])for(let r=0;r<P;r+=3)for(let d=0;d<=r;d++)for(let j0=0;j0<P;j0+=2)for(let k=0;k<M;k++)for(let a=0;a<P;a++)for(let B=0;B<4;B++)for(let jH=0;jH<4;jH++){
 let G=h(j0,(a-d+P)%P),c=a<r&&a>=d,u=h(jH,B),u1=h(jH,B+1);
 const vals=Array.from({length:M},(_,x)=>Number(G&&h(jH,B+((x+Number(c))>=M))&&h(k,(x+Number(c))%M)));
 for(let l=0;l<M;l++)for(let x=0;x<l;x++)if(h(x,l))vals[l]^=vals[x];
 const p=Array(M).fill(0);
 if(G&&u)p[k]^=1;
 if(G&&c&&u&&k>0)p[k-1]^=1;
 if(G&&c&&k===0&&u!==u1)p[M-1]^=1;
 if(vals.some((v,i)=>v!==p[i]))throw Error("pulse formula");n++;
}
return n;
}
const fixtures=pulseFixtures();
const all=[[32,256,31,32],[64,256,63,40],[128,256,127,48],[128,512,127,48]].map(x=>scan(...x));
const restricted=[[64,256,31],[128,512,63]].map(x=>scanUnborrowed(...x,true));
if(fixtures!==1557248||all.map(x=>x.min).join()!=="384,384,384,768"||restricted.map(x=>x.min).join()!=="766,1536")throw Error("unexpected exact result");
console.log(JSON.stringify({fixtures,all,restricted},null,2));