function flex(limit,ds){
const z=new Uint8Array((limit>>4)+1),get=p=>z[p>>4]&(1<<((p>>1)&7)),set=p=>z[p>>4]|=1<<((p>>1)&7);
for(let p=3;p*p<=limit;p+=2)if(!get(p))for(let v=p*p;v<=limit;v+=2*p)set(v);
const P=new Uint32Array(Math.ceil(limit/(Math.log(limit)-1.15))+500),g=new Uint16Array(P.length);let N=0;
for(let p=3;p<=limit;p+=2)if(!get(p)){if(N===P.length)throw Error("tight budget");if(N)g[N-1]=(p-P[N-1])/2;P[N++]=p;}
const out=[],sz=2**Math.ceil(Math.log2(N*1.1)),head=new Uint32Array(sz),next=new Uint32Array(N),hs=new Uint32Array(N);
const gcd=(a,b)=>{for(b=Math.abs(b);b;){let t=a%b;a=b;b=t;}return a;};
for(const d of ds){
 head.fill(0);let x=0,pow=1;const base=0x9e3779b1;
 for(let j=0;j<d;j++){x=(Math.imul(x,base)+g[j+1])>>>0;if(j+1<d)pow=Math.imul(pow,base)>>>0;}
 let match=0,late=0,examples=[],once=null;
 for(let i=0;i+d+1<N;i++){
  hs[i]=x;
  let mix=Math.imul(x^(x>>>16),0x7feb352d);mix=Math.imul(mix^(mix>>>15),0x846ca68b);const k=(mix^(mix>>>16))&(sz-1);
  scan:for(let jw=head[k];jw;jw=next[jw-1]){
   const j=jw-1;if(hs[j]!==x||g[i]===g[j])continue;
   for(let t=1;t<=d;t++)if(g[i+t]!==g[j+t])continue scan;
   match++;
   const lo=g[i]<g[j]?i:j,hi=lo===i?j:i;
   const delta=g[hi]-g[lo],M=gcd(delta,(P[i+1]-P[j+1])/2);if(M<2)continue;
   let row=Array.from(g.slice(i+1,i+d+1)),B=0,prev=0,l=g[lo],r=g[hi],same=true,sgn=[];
   while(row.length){prev=B;B=row[0];let a=l-B,b=r-B;sgn.push(Math.sign(a));if(row.length>1&&Math.sign(a)!==Math.sign(b)){same=false;break;}if(row.length===1&&a*b>=0){same=false;break;}l=Math.abs(a);r=Math.abs(b);row=row.slice(1).map((v,j)=>Math.abs(v-row[j]));}
   if(same){
    late++;const o={d,M,delta,lo:Array.from(P.slice(lo,lo+d+2)),hi:Array.from(P.slice(hi,hi+d+2)),previous:prev,B,apices:[l,r],sgn,residueHidden:(l-r)%M===0};if(!o.residueHidden&&examples.length<6)examples.push(o);if(!o.residueHidden&&delta===M&&!once)once=o;
   }
  }
  next[i]=head[k];head[k]=i+1;
  x=(Math.imul((x-Math.imul(pow,g[i+1]))|0,base)+g[i+d+1])>>>0;
 }
 out.push({d,N,match,late,examples,once});
}
return out;
}
console.log(JSON.stringify(flex(250000000,[11,12,13]),null,2));
