// Cross-ratio quotient checks for several fields, plus all subset sizes at 9.
function field(p,P){
 const n=P.length,q=p**n,V=Array.from({length:q+1},(_,i)=>i),df=(a,i)=>Math.floor(a/p**i)%p;
 function add(a,b){let z=0;for(let i=0;i<n;i++)z+=((df(a,i)+df(b,i))%p)*p**i;return z;}
 function mul(a,b){const w=Array(2*n-1).fill(0);for(let i=0;i<n;i++)for(let j=0;j<n;j++)w[i+j]+=df(a,i)*df(b,j);
  for(let i=2*n-2;i>=n;i--)for(let j=0;j<n;j++)w[i-n+j]+=w[i]*P[j];
  return w.slice(0,n).reduce((s,v,i)=>s+(v%p)*p**i,0);}
 function pow(a,k){let r=1;for(;k;k=Math.floor(k/2),a=mul(a,a))if(k%2)r=mul(r,a);return r;}
 return {p,n,q,V,add,mul,pow};
}
function formula(s,d){
 const tau=s%2, eta=s%3===1?2:s%3===0?1:0;
 return (s-2+3*(d%2?tau:s)+2*(d%3?eta:s+1))/6;
}
function test(F){
 const {p,n,q,V,add,mul,pow}=F,cl=[];
 const sub=(a,b)=>add(a,mul(p-1,b)), reps=Array(q).fill(-1);
 for(let a=2;a<q;a++)if(reps[a]<0){
  const inv=pow(a,q-2),b=sub(1,a),bi=pow(b,q-2);
  const t=[a,b,inv,bi,sub(1,inv),sub(1,bi)];
  t.forEach(z=>reps[z]=a);cl.push(a);
 }
 const fixed=[];
 for(let e=1;e<=n;e++)if(n%e===0){
  let c=cl.filter(a=>reps[pow(a,p**e)]===a).length;
  if(c!==formula(p**e,n/e))throw Error(JSON.stringify({q,e,c}));
  fixed.push([e,c]);
 }
 const hist={};for(const a of cl){let b=reps[pow(a,p)],k=1;while(b!==a){b=reps[pow(b,p)];k++}hist[k]=(hist[k]??0)+1;}
 return {q,fixed,cycles:Object.fromEntries(Object.entries(hist).map(([l,n])=>[l,n/Number(l)]))};
}

function testOdd(F){
 const {p,q,V,add,mul,pow}=F,I=q,s=Math.sqrt(q),sub=(a,b)=>add(a,mul(p-1,b)),det=(a,b)=>a===I?(b===I?0:1):b===I?p-1:sub(a,b);
 function norm(a,b,c,x){return x===a?I:mul(mul(det(x,b),det(c,a)),pow(mul(det(x,a),det(c,b)),q-2));}
 function frames(X){return X.flatMap(a=>X.filter(b=>b!==a).flatMap(b=>X.filter(c=>c!==a&&c!==b).map(c=>[a,b,c])));}
 const phi=x=>x===I?I:pow(x,s);
 const fixed=new Set(),bad=new Set(),split=[];
 for(let r=1;r<q;r++)if(pow(r,s+1)===p-1){
  const X=[I,1,p-1,r,mul(p-1,r)],Y=X.map(phi),S=new Set(X);
  let name=null,no=true,lin=0;
  for(const F of frames(X)){
   const ord=X.map(x=>norm(...F,x)).sort((a,b)=>a-b).join(",");if(name===null||ord<name)name=ord;
   const g=Array(q+1);V.forEach(x=>g[norm(...F,x)]=x);
   const map=V.map(x=>g[norm(...Y.slice(0,3),phi(x))]);
   if(X.every(x=>S.has(map[x]))&&V.every(x=>map[map[x]]===x))no=false;
   const L=X.map(x=>g[norm(...X.slice(0,3),x)]);if(L.every(x=>S.has(x)))lin++;
  }
  if(no){bad.add(name);if(!split.includes(lin))split.push(lin);}else fixed.add(name);
 }
 const expect=(s+1-(s%4===1?2:0))/4;
 if(bad.size!==expect||[...bad].some(x=>fixed.has(x)))throw Error(JSON.stringify({s,expect,bad:[...bad],fixed:[...fixed]}));
 return {s,obstructed:bad.size,stabilizerSizes:split.sort((a,b)=>a-b)};
}
console.log([field(3,[2,0]),field(5,[3,0]),field(7,[3,0]),field(11,[2,0]),field(13,[2,0])].map(testOdd));