function search(limit,M,p,d,idx){
 const z=new Uint8Array(limit+1),P=[];for(let i=2;i<=limit;i++)if(!z[i]){if(i>2)P.push(i);if(i*i<=limit)for(let j=i*i;j<=limit;j+=i)z[j]=1;}
 const G=P.slice(1).map((x,i)=>(x-P[i])/2),L=M*p,bank=new Map(),out=[];
 const make=(a)=>{let h=[a];while(a.length>1){a=a.slice(1).map((x,j)=>Math.abs(x-a[j]));h.push(a);}return h;};
 const norm=(x,m)=>(x%m+m)%m;
 let examined=0;
 for(let i=0;i+d<G.length;i++){
  const g=G.slice(i,i+d+1),v=g[idx],tags=g.map((x,j)=>j===idx?x%L:x),key=P[i]%(2*L)+":"+tags.join(",");
  const es=bank.get(key)??[];for(const j of es){
   if(G[j+idx]===v)continue;const a=make(g),b=make(G.slice(j,j+d+1));if(a.some((r,k)=>r.some((x,l)=>(x-b[k][l])%M)))continue;
   if(!((a[d][0]-b[d][0])%L))continue;
   const s=[],op=[],zero=[];
   for(let t=0;t<d;t++)for(let k=0;k+1<a[t].length;k++){
    let x=a[t][k+1]-a[t][k],y=b[t][k+1]-b[t][k],sig=x?Math.sign(x):y?Math.sign(y):1,eps=y?Math.sign(y):sig;
    const val=norm((sig-eps)*y/M,p);
    if(x*y<0)op.push([t+1,k,x,y,val]);
    if(val)s.push([t+1,k, val]);
    if(!x||!y)zero.push([t+1,k,x,y]);
   }
   examined++;
   if(s.length!==1)continue;const [r,k,sig]=s[0];if(r===d||k===0||k===a[r].length-1)continue;
   out.push({M,p,d,idx,A:P.slice(i,i+d+2),B:P.slice(j,j+d+2),gA:a[0],gB:b[0],apices:[a[d][0],b[d][0]],s,op,zero});
   if(out.length>=3)return {out,examined};
  }
  if(!es.some(j=>G[j+idx]===v)){es.push(i);bank.set(key,es);}
 }
 return {out,examined};
}
console.log(JSON.stringify([[1000000,3,3,4,2],[2000000,3,3,5,2],[5000000,3,5,5,2]].map(x=>search(...x)),null,2));
