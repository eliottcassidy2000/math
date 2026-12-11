const q=5,n=q+1;
const mod=x=>(x%q+q)%q;
function key(a){return a.join("");}
function* compositions(total,slots,prefix=[]){
 if(slots===1){yield [...prefix,total];return;}
 for(let x=0;x<=total;x++)yield*compositions(total-x,slots-1,[...prefix,x]);
}
function transform(a,k,b){let out=Array(q).fill(0);for(let i=0;i<q;i++)out[mod(k*i+b)]=a[i];return out;}
function factorial(n){let r=1;for(let i=2;i<=n;i++)r*=i;return r;}
let seen=new Set(),rows=[],total=0;
for(const a of compositions(n,q))if(!seen.has(key(a))){
 const orb=new Set();for(let k=1;k<q;k++)for(let b=0;b<q;b++)orb.add(key(transform(a,k,b)));
 for(const k of orb)seen.add(k);
 const M=Math.max(...a),apices=M===n?q+2:M===n-1?2:1;
 const distinct=factorial(n)/a.reduce((s,r)=>s*factorial(r),1);
 const charts=((q+2)*orb.size*distinct)/(q*apices);
 rows.push({canon:[...orb].sort()[0],type:a.filter(Boolean).sort((a,b)=>b-a).join("+"),apices,charts});
 total+=charts;
}
if(rows.length!==14||seen.size!==210||total!==21785)throw Error("audit");
console.log({rows,total});
function C(n,k){let a=1n;for(let i=1;i<=k;i++)a=a*BigInt(n+1-i)/BigInt(i);return a;}
function phi(d){let n=0;for(let a=1;a<=d;a++){let x=a,y=d;while(y)[x,y]=[y,x%y];if(x===1)n++;}return n;}
function burnside(q){
 let sum=C(2*q,q-1);
 for(let d=2;d<q;d++)if((q-1)%d===0)sum+=BigInt(q*phi(d))*C(Math.floor((q+1)/d)+(q-1)/d,(q-1)/d);
 return (sum/BigInt(q*(q-1))).toString();
}
const table=[3,5,7,11,13,17,19].map(q=>[q,burnside(q)]);
if(burnside(5)!=="14")throw Error("Burnside");
console.log({table});
