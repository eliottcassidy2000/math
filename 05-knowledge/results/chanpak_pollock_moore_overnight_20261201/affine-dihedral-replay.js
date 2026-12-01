
function dihedral(cap){
const p=13,n=14, mod=(x,q=p)=>(x%q+q)%q;
const mul=(a,b)=>mod(a%7+(a<7?1:-1)*(b%7),7)+7*((a>=7)^(b>=7));
const inv=a=>a<7?mod(-a,7):a;
const A=new Int8Array(n).fill(-1),R=Array.from(A,()=>[]), seen=new Set();
const fi=Array.from({length:p},(_,x)=>{for(let i=1;i<p;i++)if(i*x%p===1)return i;return 0;});
for(let d=1;d<n;d++){let k=Array.from(A,(_,i)=>i).filter(i=>i&&i!==d);
 for(let u=0;u<k.length;u++)for(let s=u+1;s<k.length;s++){
  let i=k[u],j=k[s],v=new Int8Array(n);v[i]++;v[mul(inv(d),i)]--;v[j]--;v[mul(inv(d),j)]++;
  let t=fi[mod(v.find(x=>x))],v0=Array.from(v,x=>mod(x*t));
  if(!t)throw Error('zero identity');
  if(seen.has(v0.join()))continue;seen.add(v0.join());
  let l=[];for(let i=1;i<n;i++)if(v0[i])l.push([i,v0[i]]);
  for(let [i,c] of l)R[i].push([fi[c],l]);
 }}
let nodes=0,best=0,truncated=false;
function search(depth){
 if(++nodes>cap){truncated=true;return false;}
 best=Math.max(best,depth);
 let b=-1,c=p+1,poss=0;
 for(let i=1;i<n;i++)if(A[i]<0){let mask=(1<<p)-1;
  for(let [iv,l] of R[i]){let s=0,known=true;for(let [j,k] of l)if(i!==j){if(A[j]<0){known=false;break;}s+=k*A[j];}
   if(known)mask&=~(1<<mod(-s*iv));}
  let q=0;for(let w=mask;w;w&=w-1)q++;
  if(!q)return false;if(q<c){c=q;b=i;poss=mask;}}
 if(b<0)return [...seen].every(q=>{const l=q.split(',').map(Number);return mod(l.reduce((s,x,i)=>s+(i?x*A[i]:0),0))!==0;});
 for(let w=poss;w&&!truncated;w&=w-1){ A[b]=31-Math.clz32(w&-w);if(search(depth+1))return true;A[b]=-1;}
 return false;
}
A[1]=0;
for(let i=2;i<n&&!truncated;i++){A[i]=1;if(search(i))return {nodes,best,found:true,A:Array.from(A),rules:seen.size};A[i]=0;}
return {nodes,best,found:false,truncated,rules:seen.size};
}

const x=dihedral(1000000);
if(x.found||x.truncated||x.nodes!==24428||x.rules!==420)throw Error(JSON.stringify(x));
console.log('Dihedral affine table excluded after '+x.nodes+' search nodes.');
