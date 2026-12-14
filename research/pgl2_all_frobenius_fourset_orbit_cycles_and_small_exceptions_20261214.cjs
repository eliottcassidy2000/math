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
const out=[field(2,[1,1]),field(2,[1,1,0]),field(2,[1,1,0,0]),field(2,[1,1,0,0,0,0]),field(3,[2,0]),field(3,[1,1,0]),field(5,[3,0])].map(test);
function all9(){
 const {p,q,V,add,mul,pow}=field(3,[2,0]), I=q;
 const det=(a,b)=>a===I?(b===I?0:1):b===I?p-1:add(a,mul(p-1,b));
 const sums=[Array(q+2).fill(0),Array(q+2).fill(0)];let size=0;
 for(const a of V)for(const b of V)if(a!==b)for(const c of V)if(c!==a&&c!==b){
  const g=V.map(x=>x===a?I:mul(mul(det(x,b),det(c,a)),pow(mul(det(x,a),det(c,b)),q-2)));
  for(let t=0;t<2;t++){
    const h=t?V.map(x=>g[x===I?I:pow(x,p)]):g, seen=new Set(), A=Array(q+2).fill(0);A[0]=1;
    for(const x of V)if(!seen.has(x)){let y=x,l=0;do{seen.add(y);l++;y=h[y];}while(x!==y);for(let i=q+1;i>=l;i--)A[i]+=A[i-l];}
    A.forEach((v,i)=>sums[t][i]+=v);
  }size++;
 }
 const r=sums.map(a=>a.map(v=>v/size));
 if(r[0].join()!==r[1].join()||r[0][5]!==2)throw Error("q=9 subset check");
 return r[0];
} 
console.log(JSON.stringify({out,all9:all9()}));

function chartTest(F){
 const {p,n,q,V,add,mul,pow}=F, inf=q;
 const det=(a,b)=>a===inf?(b===inf?0:1):b===inf?p-1:add(a,mul(p-1,b));
 const sub=(a,b)=>add(a,mul(p-1,b));
 const key=x=>{const y=sub(1,x),a=pow(x,q-2),b=pow(y,q-2);return Math.min(x,y,a,b,sub(1,a),sub(1,b));};
 let checked=0;
 for(let e=1;e<=n;e++)if(n%e===0){
  const seen=new Set(), cycles=[], a=p**e;
  for(const x of V)if(!seen.has(x)){let c=[],y=x;do{c.push(y);seen.add(y);y=y===inf?inf:pow(y,a);}while(y!==x);if(c.length<=4)cycles.push(c);}
  const keys=new Set();
  function take(i,w){
    if(w.length===4){const [A,B,C,D]=w;const u=mul(mul(det(D,B),det(C,A)),pow(mul(det(D,A),det(C,B)),q-2));keys.add(key(u));return;}
    for(let j=i;j<cycles.length;j++)if(w.length+cycles[j].length<=4)take(j+1,[...w,...cycles[j]]);
  }
  take(0,[]);if(keys.size!==formula(a,n/e))throw Error(JSON.stringify({q,e,keys:[...keys]}));checked++;
 }
 return checked;
}
console.log({stableChartChecks:[field(2,[1,1]),field(2,[1,1,0]),field(2,[1,1,0,0]),field(3,[2,0]),field(3,[1,1,0]),field(5,[3,0])].map(chartTest).reduce((a,b)=>a+b,0)});