function field(p,P){
 const n=P.length,q=p**n,df=(a,i)=>Math.floor(a/p**i)%p;
 function add(a,b){let z=0;for(let i=0;i<n;i++)z+=((df(a,i)+df(b,i))%p)*p**i;return z;}
 function mul(a,b){const w=Array(2*n-1).fill(0);for(let i=0;i<n;i++)for(let j=0;j<n;j++)w[i+j]+=df(a,i)*df(b,j);
  for(let i=2*n-2;i>=n;i--)for(let j=0;j<n;j++)w[i-n+j]+=w[i]*P[j];
  return w.slice(0,n).reduce((s,v,i)=>s+(v%p)*p**i,0);}
 function pow(a,k){let r=1;for(;k;k=Math.floor(k/2),a=mul(a,a))if(k%2)r=mul(r,a);return r;}
 return {p,n,q,add,mul,pow};
}
function scan(F, d){
 const {p,q,add,mul,pow}=F,s=Math.sqrt(q),I=q;
 const det=(a,b)=>a===I?(b===I?0:1):b===I?p-1:add(a,mul(p-1,b));
 const norm=(a,b,c,x)=>x===a?I:mul(mul(det(x,b),det(c,a)),pow(mul(det(x,a),det(c,b)),q-2));
 if(Array.from({length:q-1},(_,i)=>i+1).some(x=>pow(x,q-1)!==1))throw Error("not field");
 for(let a=1;a<q;a++){
  const z=pow(a,s+1);if(pow(z,d)!==1||pow(z,d/2)===1)continue;
  const X=[I,...Array.from({length:d},(_,i)=>pow(z,i)),...Array.from({length:d},(_,i)=>mul(a,pow(z,i)))];
  if(new Set(X).size!==X.length)continue;
  let stab=0,lifts=new Set(),U=new Set(X),V=Array.from({length:q+1},(_,i)=>i),T=X.slice(0,3).map(x=>x===I?I:pow(x,s));
  for(const x of X)for(const y of X)if(y!==x)for(const w of X)if(w!==x&&w!==y){
    const G=Array(q+1);for(const v of V)G[norm(x,y,w,v)]=v;
    if(X.every(v=>U.has(G[norm(...X.slice(0,3),v)])))stab++;
    const Rh=v=>G[norm(...T,v===I?I:pow(v,s))];
    if(X.every(v=>U.has(Rh(v)))){
      const M=V.map(v=>Rh(Rh(v)));let order=1,W=M;
      while(W.some((t,i)=>t!==i)){if(order>q+1)throw Error("invalid permutation");W=W.map(v=>M[v]);order++;}
      lifts.add(order);
    }
  }
  if(stab===d&&lifts.size===1&&lifts.has(d))return {s,d,a,z,b:pow(a,d),stab, X};
 }
 return {s,d,none:true};
}
const out=[scan(field(5,[3,0]),4),scan(field(3,[1,2,0,0]),4),scan(field(3,[1,2,0,0]),8)];
console.log(out);