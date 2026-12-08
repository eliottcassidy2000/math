const pop=x=>{let k=0;while(x){x&=x-1n;k++;}return k;};
const bit=i=>1n<<BigInt(i);
function makeP(){let pairs=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)pairs.push(bit(i)|bit(j));
return pairs.map(a=>pairs.reduce((r,b,j)=>r|((a&b)?0n:bit(j)),0n));}
function makeH(){let n=50,r=Array(n).fill(0n);
function e(i,j){r[i]|=bit(j);r[j]|=bit(i);}
for(let a=0;a<5;a++)for(let x=0;x<5;x++){e(5*a+x,5*a+(x+1)%5);e(25+5*a+x,25+5*a+(x+2)%5);for(let b=0;b<5;b++)e(5*a+x,25+5*b+(x+a*b)%5);}
return r;}
function arf(rows){
 let n=rows.length,ones=bit(n)-1n,d=pop(rows[0]);
 for(let i=0;i<n;i++)for(let j=0;j<n;j++)if(pop(rows[i]&rows[j])!==(i===j?d:(rows[i]&bit(j))?0:1))throw Error("not Moore");
 let norm=x=>(x&1n)?x^ones:x,Out=[];
 for(let s of [0,1]){let basis=new Map();
 for(let i=1;i<n;i++){let x=bit(0)|bit(i);let y=norm(rows[0]^rows[i]^(s?x:0n));while(y){let b=y&-y;if(basis.has(b))y^=basis.get(b);else{basis.set(b,y);break;}}}
 let v=[...basis.values()],p=0;const B=(x,y)=>pop(x&y)&1,Q=x=>(pop(x)>>1)&1;
 while(v.length){let a=v.pop(),j=v.findIndex(b=>B(a,b));if(j<0)throw Error("radical");let b=v.splice(j,1)[0];p^=Q(a)&Q(b);v=v.map(x=>x^(B(x,b)?a:0n)^(B(x,a)?b:0n));}
 Out.push([basis.size,p]);}
 return Out;
}
function golay(p){
 let res=new Set(Array.from({length:p-1},(_,j)=>(j+1)**2%p));
 function build(plus){let rows=Array.from({length:p},(_,i)=>Array.from({length:p},(_,j)=>i!==j&&(res.has((j-i+p)%p)===plus)?bit(j):0n).reduce((a,b)=>a|b,bit(p)));
 let B=new Map();for(let x of rows)while(x){let v=x&-x;if(B.has(v))x^=B.get(v);else{B.set(v,x);break;}}
 let C=[0n];for(let a of B.values())C.push(...C.map(b=>b^a));return [B,C];}
 let [B,C]=build(true),[D,E]=build(false),h={};for(let x of C)h[pop(x)]=(h[pop(x)]||0)+1;let common=C.filter(x=>E.includes(x));
return {p,dims:[B.size,D.size],h,common:common.map(String)};
}
function projective(p){const inv=Array(p).fill(0);for(let x=1;x<p;x++)for(let y=1;y<p;y++)if(x*y%p===1)inv[x]=y;
 let group={},seen=0;for(let a=0;a<p;a++)for(let b=0;b<p;b++)for(let c=0;c<p;c++)for(let d=0;d<p;d++){if((a||b||c||d)!==1||((a*d-b*c)%p===0))continue;
  const f=x=>x===p?(c?a*inv[c]%p:p):((c*x+d)%p?(a*x+b)*inv[(c*x+d)%p]%p:p);
  let v=new Set(),s=[];for(let x=0;x<=p;x++)if(!v.has(x)){let p0=x,n=0;while(!v.has(p0)){v.add(p0);n++;p0=f(p0);}s.push(n);}
  let h={};for(let i of s)h[i]=(h[i]||0)+1;let k=Object.entries(h).map(([a,b])=>a+"^"+b).join(" ");group[k]=(group[k]||0)+1;seen++;
 }return {seen,group};}
function series(N,factors,offset=1,mod=0n){
 let a=Array(N+1).fill(0n);a[offset]=1n;
 for(let [d,e] of factors)for(let n=d;n<=N;n+=d)for(let j=0;j<Math.abs(e);j++){
  if(e>=0){for(let m=N;m>=n;m--)a[m]-=a[m-n];}
  else{for(let m=n;m<=N;m++)a[m]+=a[m-n];}
  if(mod)for(let m=0;m<=N;m++)a[m]=(a[m]%mod+mod)%mod;
 }
 return a;}
function binom(n,k){let z=1n;for(let j=1;j<=k;j++)z=z*BigInt(n-j+1)/BigInt(j);return z;}
function ap(n){let z=0n;for(let j=0;j<=n;j++)z+=(binom(n,j)*binom(n+j,j))**2n;return z;}
function checkEta(){
 let N=80,e8=series(N,[[2,4],[4,4]]),e6=series(N,[[1,2],[2,2],[3,2],[6,2]]),p=series(N,[[1,1],[23,1]],1,23n),d=series(N,[[1,24]],1,23n);
 if(p.some((a,i)=>a!==d[i]))throw Error("Frobenius");
 let t=series(N,[[1,12],[2,-12],[3,-12],[6,12]]),g=series(N,[[1,-5],[2,7],[3,7],[6,-5]],0);
 const mult=(x,y)=>x.map((_,n)=>x.slice(0,n+1).reduce((a,v,i)=>a+v*y[n-i],0n));
 if(mult(t,mult(g,g)).some((a,i)=>a!==e6[i]))throw Error("eta identity");
 let checks=[];for(let p of [3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79]){
 let a=ap((p-1)/2),b=e8[p];if((a-b)%BigInt(p*p))throw Error("Apery");checks.push([p,String(a%BigInt(p*p)),String(b)]);}
 return checks;}
console.log(JSON.stringify({Petersen:arf(makeP()),HoffmanSingleton:arf(makeH()),Paley:[golay(7),golay(23)],PGL:projective(23),Apery:checkEta()}));