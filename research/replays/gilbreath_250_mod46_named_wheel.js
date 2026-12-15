const P=387096383, L=-10, R=235, low=387096007, high=387101047;
function prime(n){if(n<2)return false;if(n%2===0)return n===2;for(let k=3;k*k<=n;k+=2)if(n%k===0)return false;return true;}
const raw=[];for(let z=low;z<=high;z+=2)if(prime(z))raw.push(z);

const step=a=>a.slice(1).map((v,i)=>Math.abs(v-a[i]));

function chart(m,W,c=1000000,named=null){
 const n=raw.length-1,r=[raw[0]];for(let i=1;i<=n;i++)r.push(r[i-1]+1+(raw[i]-raw[i-1]-1)%m);
 const K=(raw[n]-r[n])/m,C=Array.from({length:n+1},()=>new Uint32Array(K+1));C[n][K]=1;
 for(let i=n-1;i>=0;i--){let x=0;for(let k=K;k>=0;k--){x=Math.min(c+1,x+C[i+1][k]);if(W.every(p=>(r[i]+m*k)%p)&&(!named||named.every(([j,p])=>j!==i+L||(r[i]+m*k)%p)))C[i][k]=x;}}
 const nL=C[0][0];return {m,W,nL,K,C,r,n};
}

function enumerate(S,fn){const {m,r,C,K,n}=S,Q=[r[0]];function go(i,t){if(i>n){fn(Q);return;}for(let j=t;j<=K;j++)if(C[i][j]){Q.push(r[i]+m*j);go(i+1,j);Q.pop();}}go(1,0);}
const a=new Int32Array(raw.length),b=new Int32Array(raw.length);
function profile(Q,line=229){
 a.set(Q);let n=Q.length,x=a,y=b,hs=[],g=Q[-L]-Q[-L-1],sig;
 for(let d=0;d<=235;d++){
  if(d>=line)for(let i=0;i<n;i++)if(x[i]>4)hs.push([L+d+i,d,x[i]]);
  if(d===line)sig=x.subarray(0,n).join();
  for(let i=0;i<n-1;i++)y[i]=Math.abs(x[i+1]-x[i]);n--;[x,y]=[y,x];
 }return {hs,g,sig};
}
const ref=profile(raw).hs,good=new Set(ref.map(([j,d,x])=>j+":"+d+":"+x));
function probe(m,W,named=null){
 const c=chart(m,W,20000,named);if(c.nL>20000)return {m,W,n:">20000"};
 const rows=new Set(),R=new Map(),hot=new Set();let bad=0,first=[];
 enumerate(c,Q=>{const r=profile(Q);rows.add(r.sig);
  if(r.hs.some(([j,d,x])=>!good.has(j+":"+d+":"+x))){bad++;if(!first.length)first=[r.g,r.hs.filter(([j,d,x])=>!good.has(j+":"+d+":"+x)).slice(0,3),Q.flatMap((x,i)=>x!==raw[i]?[[L+i,x-raw[i]]]:[])];}
  if(r.hs.length)hot.add(r.g);R.set(r.g,1+(R.get(r.g)||0));});
 return {m,W,n:c.nL,rows:rows.size,bad,hot:[...hot],first};
}
function factor(x){const s=[];for(let p=2;p*p<=x;p++)if(x%p===0){s.push(p);while(x%p===0)x/=p;}if(x>1)s.push(x);return s;}

for(const W of [[3,5,7],[3,5,7,11]]){
 const bad=[]; enumerate(chart(46,W),Q=>{const r=profile(Q);if(r.hs.some(([j,d,x])=>!good.has(j+":"+d+":"+x)))bad.push(Q.slice());});
 const M=new Map();for(let i=0;i<bad.length;i++)for(let j=1;j<bad[i].length-1;j++)for(const q of bad[i][j]===raw[j]?[]:factor(bad[i][j])){
  const k=(j+L)+":"+q;M.set(k,(M.get(k)||0)|1<<i);}
 const dp=new Map([[0,[]]]);
 for(const [a,s]of M)for(const [t,v]of [...dp])if(!dp.has(t|s)||dp.get(t|s).length>v.length+1)dp.set(t|s,[...v,a]);
 const U=(1<<bad.length)-1, V=dp.get(U);
 if(bad.length!==(W.length===3?8:1)||V.length!==(W.length===3?3:1))throw Error("named minimum");console.log({W,n:bad.length,V,witness:[...M]});
}

const r=probe(46,[3,5,7,11],[[165,17]]),s=probe(46,[3,5,7],[[32,29],[203,11],[150,11]]);
if(r.n!==120||r.rows!==13||r.bad||s.n!==240||s.rows!==25||s.bad)throw Error("certificate");
console.log(r,s);
