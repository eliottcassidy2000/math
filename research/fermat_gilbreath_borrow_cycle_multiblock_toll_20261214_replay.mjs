function scan(P,M,r,K=P,T=2){
 const N=P*((T+1)*M+1), lim=Math.ceil((N+1)*(Math.log(N+1)+Math.log(Math.log(N+1))+1)),z=new Uint8Array((lim>>1)+1),a=[];
 for(let p=3;p*p<=lim;p+=2)if(!z[p>>1])for(let j=p*p;j<=lim;j+=2*p)z[j>>1]=1;
 let lastPrime=0;for(let p=3;p<=lim&&a.length<N;p+=2)if(!z[p>>1]){a.push((p>>1)&1);lastPrime=p;}
 if(a.length!==N)throw Error("short prime tape");
 const hm=(1n<<BigInt(M))-1n,proj=(1n<<BigInt(K))-1n;
 const B=Array.from({length:T*M+2},()=>Array(M).fill(0n));
 for(let y=0;y<P;y++){
  let x=0n;for(let t=0;t<=(T+1)*M;t++){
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
    let a=0,b=0;const price=v=>v?(one.has(v)?1:two.has(v)?2:3):0;
    const vv=Array(T),comb=Array(1<<T);
    for(let k=0;k<M;k++){
     for(let j=0;j<T;j++){const v=w+j*M;vv[j]=(rot(B[v+1][k])&h)|(rot(B[v][k])&mid)|(rot(B[v-1][k])&l);}
     comb[0]=0n;let total=0;
     for(let j=0,kc=1;j<T;j++,kc*=2)for(let v=0;v<kc;v++){comb[kc+v]=comb[v]^vv[j];total+=price(comb[kc+v]);}
     const cost=Math.ceil(total/2**(T-1));
     if(k&1)b+=cost;else a+=cost;
     if(k===0){takeB=cost;continue;}
     [takeA,skipA]=[skipA+cost,Math.max(skipA,takeA)];
     [takeB,skipB]=[skipB+cost,Math.max(skipB,takeB)];
    }
    const cost=Math.max(takeA,skipA,skipB);
    if(cost<Math.max(a,b))throw Error("cycle packing failure");
    if(cost<min||minP===null){min=cost;minP={s,w,even:a,odd:b};}
    nCases++;
   }
 }
 return {P,M,r,K,T,N,lastPrime,one:one.size,two:two.size,min,minP,nCases,toll:min-r-1,wallGap:2*(min-r+1)};
}
const tests=[[32,256,31,32,2],[64,256,63,40,2],[128,256,127,48,2],[128,256,127,48,3],[128,512,127,48,2]].map(x=>scan(...x));
if(tests.map(x=>x.min).join()!=="640,640,640,768,1280")throw Error(JSON.stringify(tests));
console.log(JSON.stringify(tests,null,2));
