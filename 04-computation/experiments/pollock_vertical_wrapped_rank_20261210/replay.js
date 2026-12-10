function root(a,z,x){
 let par=0;while(a[x]!==x){par^=z[x];x=a[x];}
 return [x,par];
}
function direct(n,mask){
 const a=Array.from({length:n},(_,i)=>i),z=new Uint8Array(n);let rank=0,ok=true;
 const join=(i,j,s)=>{
  const [u,p]=root(a,z,i),[v,q]=root(a,z,j);
  if(u===v){if((p^q)!==s)ok=false;}
  else{a[u]=v;z[u]=p^q^s;rank++;}
 };
 for(let i=0;i<n;i++)if(mask>>i&1){join(i,(i+1)%n,1);join((i+n-1)%n,(i+2)%n,0);}
 return [ok,rank];
}
function quotient(n,mask){
 if(!mask)return [true,0];
 if(mask===(1<<n)-1)return [false,null];
 const on=i=>mask>>(i%n)&1;
 let start=0;while(!on(start)||on(start+n-1))start++;
 let k=0,s=0,inner=0,seq=[];
 for(let i=start;i<start+n;){
  let a=0,b=0;
  while(on(i)){a++;i++;}
  while(i<start+n&&!on(i)){b++;i++;}
  if(a>2)return [false,null];
  k+=a;
  if(a===1){s++;seq.push("S");}else seq.push("P");
  if(b>=2){seq.push("G");inner+=b-2;}
 }
 const seps=seq.map((a,i)=>a==="S"?-1:i).filter(i=>i>=0);
 let pinned=0,foot=0,ok=true,free=inner>0;
 for(let t=0;t<seps.length;t++){
  const i=seps[t],j0=seps[(t+1)%seps.length],j=j0<=i?j0+seq.length:j0,ell=j-i-1;
  const p=seq[i]==="P",q=seq[j0]==="P";
  if(p&&q&&(ell&1))ok=false;
  if(p||q){pinned++;foot+=Math.floor(ell/2)+1;}
  else {if(!(ell&1))free=true;foot+=Math.floor((ell+1)/2);}
 }
 if(!free&&foot%2!==1)ok=false;
 return [ok,k+s+pinned-(free?0:1)];
}
function check(n){
 const max=2*(n-2)/3, mins=Array(n+1).fill(Infinity);
 let compatible=0,boards=0,shapes=0;
 for(let z=0;z<1<<n;z++){
  const [q,b]=quotient(n,z);
  if(b===null && n>17)continue;
  const [p,a]=direct(n,z);
  if(p!==q||(b!==null&&a!==b))throw Error(JSON.stringify([n,z,p,q,a,b]));
  boards++;if(b!==null)shapes++;
  if(!p)continue;
  compatible++;
  let k=0;for(let x=z;x;x&=x-1)k++;
  mins[k]=Math.min(mins[k],a);
 }
 for(let k=0;k<=n;k++){
  const v=k>max?Infinity:k===0?0:k===1?2:k+Math.ceil(k/2)+1;
  if(mins[k]!==v)throw Error(JSON.stringify([n,k,mins[k],v]));
 }
 console.log({n,boards,shapes,compatible,maximum:max,finiteMinima:mins.slice(0,max+1)});
}
for(const n of [11,17,23])check(n);