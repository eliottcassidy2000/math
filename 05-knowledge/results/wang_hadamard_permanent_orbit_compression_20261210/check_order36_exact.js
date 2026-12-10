// Exact BigInt counterpart of PGL-SIGN-PATTERNS.md.
const calculate = (q,primes)=>{
const n=q+1,N=1<<n, mod=(x,p)=>((x%p)+p)%p;
function need(z,msg){if(!z)throw Error(msg);}
const inv=Array(q).fill(0);for(let j=1;j<q;j++)for(let k=1;k<q;k++)if(j*k%q===1){inv[j]=k;break;}
const V=Array.from({length:q},(_,i)=>[1,i]).concat([[0,1]]);
const sq=new Set(Array.from({length:q-1},(_,i)=>(i+1)**2%q));
const C=V.map(([a,b])=>Int8Array.from(V.map(([c,d])=>{const x=mod(a*d-b*c,q);return x===0?0:sq.has(x)?1:-1;})));
const grp=[];
for(let a=0;a<q;a++)for(let b=0;b<q;b++)for(let c=0;c<q;c++)for(let d=0;d<q;d++){
 if((a||b||c||d)!==1||mod(a*d-b*c,q)===0)continue;
 grp.push(V.map(([x,y])=>{const u=mod(a*x+b*y,q),v=mod(c*x+d*y,q);return u?v*inv[u]%q:q;}));
}
need(grp.length===q*(q*q-1),"PGL order");
const covered=new Uint8Array(N), reps=[];
for(let m=0;m<N;m++)if(!covered[m]){
 let size=0;for(const g of grp){let dest=0,s=m;while(s){const b=s&-s;dest|=1<<g[31-Math.clz32(b)];s^=b;}if(!covered[dest]){covered[dest]=1;size++;}}
 need(size>0&&grp.length%size===0,"orbit");reps.push([m,size]);
}
need(reps.reduce((s,[m,c])=>s+c,0)===N,"partition");
let sum=0n, uncompressed=0n;
const bit=Array.from({length:N},(_,s)=>s.toString(2).replaceAll("0","").length);
const sign=new Int8Array(n), x=new Int16Array(n),y=new Int16Array(n);
const width=2*n+3,shift=n+1;
const tables=primes.map(p=>Int32Array.from({length:width*width},(_,i)=>mod((Math.floor(i/width)-shift)*(i%width-shift),p)));
function orbitValue(m){
 let sum=0n; sign.fill(1);
 for(let j=0;j<n;j++){x[j]=(m>>j&1)?0:1;y[j]=(m>>j&1)?-1:0;for(let i=0;i<n;i++)if(m>>i&1)x[j]+=C[i][j];else y[j]+=C[i][j];}
 const idx=new Int16Array(n);
 for(let s=0;s<N;s++){
  if(s){const i=31-Math.clz32(s&-s),delta=-2*sign[i];sign[i]=-sign[i];
   if(m>>i&1){for(let j=0;j<n;j++)x[j]+=delta*C[i][j];y[i]-=delta;}
   else{for(let j=0;j<n;j++)y[j]+=delta*C[i][j];x[i]+=delta;}}
  let j=0;for(;j<n&&x[j]&&y[j];j++)idx[j]=(x[j]+shift)*width+(y[j]+shift);
  if(j<n)continue;
  let term=1n;for(let i=0;i<n;i++)term*=BigInt(x[i]*y[i]); sum+=term;
 }
 return bit[m]%2?-sum:sum;
}
for(const [m,s] of reps) sum+=BigInt(s)*orbitValue(m);
if(q===5){for(let m=0;m<N;m++)uncompressed+=orbitValue(m);
 need(sum===uncompressed&&sum===-46080n,"direct and PGL q=5");}
return {q,group:grp.length,orbits:reps.length,permanent:String(sum),residues:primes.map(p=>Number((sum%BigInt(p)+BigInt(p))%BigInt(p)))};
};
const moduli=[27,101,103];
const control=calculate(5,moduli), target=calculate(17,moduli);
if (control.permanent!=="-46080" || target.permanent!=="125558251582465769472" || target.residues.join()!=="9,56,79") throw Error("certificate mismatch");
console.log({control,target});
