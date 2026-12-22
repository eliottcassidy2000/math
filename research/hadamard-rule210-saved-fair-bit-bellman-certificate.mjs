
function build(L,f){
 let N=4**L,states=3*N,inc=new Uint8Array(2*states),kind=new Uint8Array(states),nx=new Uint32Array(states*2*32);
 const dg=(a,b,c)=>((a&1)^((f>>(2*(b&1)+(c&1)))&1))+2*((a>>1)^((f>>(2*(b>>1)+(c>>1)))&1));
 for(let S=0;S<states;S++){
   let s=S%N,lag=(S/N)|0,d=(s&1)^((s>>1)&1),e=dg(0,s&3,(s>>2)&3);e=(e&1)^(e>>1);
   let nr=!lag&&!d&&!e;
   kind[S]=lag?2+lag:nr?0:!d?1:2;
   for(let w=0;w<2;w++){
     if((lag&&w!==lag-1)||(nr&&w===1))continue;
     let j=2*S+w,m=d&&(((f>>(2*w))^(f>>(2*w+1)))&1)?2:e?1:0;inc[j]=m;
     let al=m===2?1:m===1?4:16,vl=m===2?2:1;
     for(let a=0;a<al;a++)for(let v=0;v<vl;v++){
       let get=t=>t===2?3*v:t===1?3*w:t===-L?a&3:t===-L-1?a>>2:(s>>(-2*t))&3,ss=0;
       for(let i=0;i<L;i++){let t=m-i;ss|=dg(get(t),get(t-1),get(t-2))<<(2*i)}
       let nextLag=(m||nr)?0:1+(dg(3*w,s&3,(s>>2)&3)&1);
       nx[j*32+2*a+v]=ss+N*nextLag
     }
   }
 }
 return {N,states,inc,kind,nx}
}
function ev(h,B,S,scale){
 let {inc,nx,kind}=B,k=kind[S],j=2*S;
 if(k===0){let best=-Infinity;for(let a=0;a<16;a++)best=Math.max(best,h[nx[32*j+2*a]]);return 4*best}
 if(k===1){let best=-Infinity;for(let a=0;a<4;a++)best=Math.max(best,h[nx[32*j+2*a]]+h[nx[32*(j+1)+2*a]]);return 4*scale+2*best}
 function branch(j){
   let m=inc[j],i=32*j;
   if(m===2)return 4*scale+h[nx[i]]+h[nx[i+1]];
   let best=-Infinity,al=m===1?4:16;
   for(let a=0;a<al;a++)best=Math.max(best,h[nx[i+2*a]]);
   return 2*m*scale+2*best;
 }
 if(k===2)return branch(j)+branch(j+1);
 return 2*branch(j+k-3);
}
function iterate(L,f,T){
 let B=build(L,f),{states}=B,h=new Float64Array(states),g=new Float64Array(states);
 for(let i=0;i<T;i++){for(let S=0;S<states;S++)g[S]=ev(h,B,S,1)/4;let z=g[0];for(let S=0;S<states;S++)g[S]-=z;[h,g]=[g,h]}
 let scale=1000000,H=Int32Array.from(h,x=>Math.round(scale*x)),max=-Infinity,min=Infinity,minH=Infinity,maxH=-Infinity;
 for(let S=0;S<states;S++){let d=ev(H,B,S,scale)-4*H[S];max=Math.max(max,d);min=Math.min(min,d);minH=Math.min(minH,H[S]);maxH=Math.max(maxH,H[S]);}
 if(!Number.isSafeInteger(max)||!Number.isSafeInteger(min))throw Error('unsafe')
 return {L,f,T,states,integerMax:max,integerMin:min,slope:max/(4*scale),span:(maxH-minH)/scale}
}

function actualReplay(L,f,trials=100,depth=40){
 let B=build(L,f),F0=L+1,horizon=F0+2*depth+5,checks=0,seed=0x8a71502;
 function bit(){seed^=seed<<13;seed^=seed>>>17;seed^=seed<<5;return seed&1}
 const dg=(a,b,c)=>((a&1)^((f>>(2*(b&1)+(c&1)))&1))+2*((a>>1)^((f>>(2*(b>>1)+(c>>1)))&1));
 const encode=(a,F,lag)=>{let s=0;for(let i=0;i<L;i++)s|=a[F+1-i]<<(2*i);return s+B.N*lag};
 for(let trial=0;trial<trials;trial++){
  let a=Array.from({length:horizon+2},(_,j)=>j<=1?bit()+2*bit():3*bit()),F=F0,lag=0;
  for(let row=0;row<depth;row++){
   let S=encode(a,F,lag),kind=B.kind[S],nr=kind===0,w=nr?0:(a[F+2]&1);
   if(lag&&lag!==w+1)throw Error('saved bit');
   let j=2*S+w,m=B.inc[j],older=(m===2?0:(a[F-L+1]??0)+4*(m===0?(a[F-L]??0):0)),v=m===2?(a[F+3]&1):0;
   let expected=B.nx[j*32+2*older+v],nex=Array.from({length:horizon+2},(_,j)=>j<=1?bit()+2*bit():dg(a[j],a[j-1],a[j-2]));
   F+=m;lag=m||nr?0:1+(nex[F+2]&1);if(encode(nex,F,lag)!==expected)throw Error('actual transition');
   if(nex.slice(F+2).some(z=>z!==0&&z!==3))throw Error('frontier leak');
   a=nex;checks++;
  }
 }
 return checks
}
function averaged(L,f,T,last){
 let B=build(L,f),h=new Float64Array(B.states),g=new Float64Array(B.states),avg=new Float64Array(B.states);
 for(let i=0;i<T;i++){for(let S=0;S<B.states;S++)g[S]=ev(h,B,S,1)/4;let z=g[0];for(let S=0;S<B.states;S++)g[S]-=z;[h,g]=[g,h];if(i>=T-last)for(let S=0;S<B.states;S++)avg[S]+=h[S]/last}
 let scale=1000000,H=Int32Array.from(avg,x=>Math.round(x*scale)),cap=-Infinity,lo=Infinity,minH=Infinity,maxH=-Infinity;
 for(let i=0;i<B.states;i++){let d=ev(H,B,i,scale)-4*H[i];cap=Math.max(cap,d);lo=Math.min(lo,d);minH=Math.min(minH,H[i]);maxH=Math.max(maxH,H[i])}
 if(!Number.isSafeInteger(cap)||!Number.isSafeInteger(lo))throw Error('unsafe');
 return {L,f,T,last,states:B.states,cap,lo,slope:cap/(4*scale),span:(maxH-minH)/scale}
}

for(let f of [1,2,7,11])if(actualReplay(4,f,100,40)!==4000)throw Error('actual replay');
for(let [L,T,c] of [[8,120,1761192],[9,100,1726092]]){
 let r=averaged(L,2,T,20);
 if(r.cap!==c)throw Error('exact drift cap');console.log(r)
}
