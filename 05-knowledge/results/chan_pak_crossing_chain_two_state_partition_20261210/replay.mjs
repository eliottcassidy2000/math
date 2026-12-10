function exact(xs,ys){
 const k=xs.length;
 if(k===1){return 1+2**xs[0];}
 let ends=[[0,0],[1,0],[0,1]], gaps=[xs[0],ys[0]];
 for(let i=2;i<k;i++){
  ends.push([i,0],[i-1,1]);gaps.push(xs[i-1],ys[i-1]);
 }
 ends.push([k-1,1]);gaps.push(xs[k-1]);
 const A=[],B=[];let n=0;
 ends.forEach(([i,t],j)=>{(t?B:A)[i]=n;n+=1+(gaps[j]||0);});
 const rows=Array.from({length:n},(_,i)=>((1<<n)-1)^((1<<(i+1))-1));
 for(let i=0;i<k;i++){rows[A[i]]^=1<<B[i];rows[B[i]]|=1<<A[i];}
 let memo=new Map(),all=(1<<n)-1;
 function walk(s,i){if(s===all)return 1; const z=s*n+i;if(memo.has(z))return memo.get(z);let q=0;for(let b=rows[i]&~s;b;b&=b-1){let c=b&-b;q+=walk(s|c,31-Math.clz32(c));}memo.set(z,q);return q;}
 return rows.reduce((z,_,i)=>z+walk(1<<i,i),0);
}
function transfer(xs,ys){let a=1,b=2**xs[0];for(let i=0;i<ys.length;i++){let U=2**(ys[i]+1),V=2*3**ys[i];[a,b]=[a+U*b,2**xs[i+1]*(U*a+V*b)];}return a+b;}
let checks=0;
for(let k=2;k<=4;k++)for(let s=0;s<1<<(2*k-1);s++){
 const xs=Array.from({length:k},(_,i)=>1+(s>>i&1));
 const ys=Array.from({length:k-1},(_,i)=>1+(s>>(k+i)&1));
 if(xs.concat(ys).reduce((a,b)=>a+b,0)+2*k>17)continue;
 const h=exact(xs,ys),g=transfer(xs,ys);
 if(h!==g)throw Error(JSON.stringify({k,xs,ys,h,g}));checks++;
}
console.log({checks});

function nearestDyadic(k,a){
 const M=1<<a, mask=M-1, T=a, V=new Map();
 let three=1,two=1;const period=2**Math.max(0,a-2)+(a===2?1:0);
 for(let g=1;g<T+period;g++){
  three=three*3&mask;two=two*2&mask;const tag=two*M+three,cost=+(g<T);
  V.set(tag,Math.min(cost,V.get(tag)??Infinity));
 }
 const X=new Map();
 for(const [tag,c] of V){const t=tag>>a;X.set(t,Math.min(c,X.get(t)??Infinity));}
 let S=new Map(Array.from(X,([x,c])=>[M+x,c]));
 for(let i=1;i<k;i++){
  const N=new Map();
  for(const [tag,c] of S){
   const u=tag>>a,v=tag&mask;
   for(const [y,d] of V){
    const y2=2*(y>>a)&mask,y3=2*(y&mask)&mask;
    const uu=(u+y2*v)&mask,z=(y2*u+y3*v)&mask;
    for(const [x,e] of X){const t=uu*M+(x*z&mask);if(c+d+e<(N.get(t)??Infinity))N.set(t,c+d+e);}
   }
  }
  S=N;
 }
 const f=new Map();for(const [tag,c] of S){const t=((tag>>a)+(tag&mask)-1)&mask;if(c<(f.get(t)??Infinity))f.set(t,c);}
 return f;
}
for(let k=3;k<=6;k++)for(let a=2;a<=8;a++){
 const f=nearestDyadic(k,a),M=1<<a;if(f.get(0)!==0)throw Error("zero");
 for(let r=1;r<M;r++){
  const v=31-Math.clz32(r&-r),eta=r>>v,q=1<<(a-v);
  const subgroup=new Set([1]);for(let x=3%q;x!==1;x=x*3%q)subgroup.add(x);
  const want=eta===1&&v>=3?2:v>=5&&subgroup.has(eta)&&eta!==1?3:-1;
  if((f.get(r)??Infinity)<=3&&want===-1)throw Error("unexpected sparse chamber");
  if(want>=0&&f.get(r)!==want)throw Error("missing sharp chamber");
 }
}
console.log("28 min-plus residue tables checked");
