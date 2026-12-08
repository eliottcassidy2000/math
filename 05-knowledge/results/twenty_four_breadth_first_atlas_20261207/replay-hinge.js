function H(rows){let n=rows.length,N=1<<n,dp=new Int32Array(N*n);for(let i=0;i<n;i++)dp[(1<<i)*n+i]=1;for(let m=1;m<N;m++){let p=m*n;for(let i=0;i<n;i++)if(dp[p+i]){let j=rows[i]&~m;while(j){let z=j&-j;dp[(m|z)*n+31-Math.clz32(z)]+=dp[p+i];j-=z;}}}let h=0;for(let i=0;i<n;i++)h+=dp[(N-1)*n+i];return h;}
function ext(base,mask){let n=base.length,z=[...base,mask];for(let i=0;i<n;i++)if(!(mask>>i&1))z[i]|=1<<n;return z;}
function* T(n){if(n===1){yield [0];return;}for(const a of T(n-1))for(let i=0;i<1<<(n-1);i++)yield ext(a,i);}
function* next(base,N){for(let i=0;i<1<<base.length;i++){let z=ext(base,i);if(H(z)===N)yield z;}}
function canon(r){const n=r.length,out=r.map(x=>x.toString(2).replace(/0/g,'').length);const keys=out.map((a,i)=>a*1000000 + out.reduce((acc,v,j)=>acc+((r[i]>>j)&1? 7**v :0),0));const order=Array.from({length:n},(_,i)=>i).sort((i,j)=>keys[i]-keys[j]);let best=Infinity;function go(l){if(l===n){let code=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++) code=2*code+((r[order[i]]>>order[j])&1);if(code<best)best=code;return;}for(let k=l;k<n&&keys[order[k]]===keys[order[l]];k++){[order[k],order[l]]=[order[l],order[k]];go(l+1);[order[k],order[l]]=[order[l],order[k]];}}go(0);return best;}
function restrict(r,ids){return ids.map(x=>ids.reduce((s,y,j)=>s+(((r[x]>>y)&1)<<j),0))}
function strong(r){let seen=1;for(let j=0;j<r.length;j++)for(let i=0;i<r.length;i++)if(seen>>i&1)seen|=r[i];if(seen!==((1<<r.length)-1))return false;let t=r.map((_,i)=>r.reduce((a,b,j)=>a+(((b>>i)&1)<<j),0));seen=1;for(let j=0;j<r.length;j++)for(let i=0;i<r.length;i++)if(seen>>i&1)seen|=t[i];return seen===((1<<r.length)-1);}
function idsOf(n,z){return [...Array(n).keys()].filter(i=>z>>i&1);}

const check=(v,message)=>{if(!v)throw new Error(message)};
const flip=(r,[i,j])=>r.map((x,k)=>k===i?x^(1<<j):k===j?x^(1<<i):x);
function valid(rows) {
  for(let i=0;i<rows.length;i++){
    check(!(rows[i]>>i&1),"antireflexive");
    for(let j=i+1;j<rows.length;j++)
      check((rows[i]>>j&1)!==(rows[j]>>i&1),"exactly one edge");
  }
  return rows;
}
const cases=[
 [9,[118,64,2,87,38,14,52],[0,4],[3,6],[41,53,65,55]],
 [29,[230,248,114,21,65,88,136,60],[0,7],[2,5],[421,433,445,449]]
];
for(const [t,x,a,b,h] of cases){
 const opts=[x,flip(x,a),flip(flip(x,a),b),flip(x,b)];
 opts.forEach((q,i)=>{valid(q);check(strong(q)&&H(q)===h[i],"strong hinge board");});
 const c=[1,5,7].map(d=>(t*t+d*d)/2);
 check(c.every((v,i)=>v===h[i]),"hypotenuse sync");
 check(new Set([...a,...b]).size===4,"disjoint arc contacts");
 console.log(t,...opts.map(H),"mixed",h[2]-h[1]-h[3]+h[0]);
}
for(const [h,r] of [[5,[6,12,8,1]],[29,[46,28,56,16,33,10]],[203,[150,252,152,241,224,197,5,64]]])
 check(H(valid(r))===h&&strong(r),"strong leg witness");
let candidates=[]; for(let j=1;j<12;j++)if(144%j===0)candidates.push([144/j-j,j+144/j]);
check(candidates.length===7,"fixed-24-leg census");
