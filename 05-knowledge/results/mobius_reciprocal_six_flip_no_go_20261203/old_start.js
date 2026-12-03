
function decode(w){let n=(1+Math.sqrt(1+8*w.length))/2,A=Array.from({length:n},()=>Array(n).fill(0)),k=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){A[i][j]=+w[k++];A[j][i]=1-A[i][j]}return A}
const L=decode("1100011110110111111101101110"), B=decode("1101100110111111111010101111"), P=[6,0,1,2,3,4,5,7];
function old(n=115){let A=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>+(i<j)));for(let i=0;i<8;i++)for(let j=0;j<8;j++){A[i][j]=L[i][j];A[i+8][j+8]=B[P[j]][P[i]]}A[0][8]=0;A[8][0]=1;return A}
function sym(){const Q=decode("1110011111111110001111111111"),ids=[1,1,1,1,1,1,1,...[0,2,3,4,5,6,7]],A=ids.map((i,u)=>ids.map((j,v)=>i===j?+[1,2,3].includes((v-u+7)%7):Q[i][j]));for(const r of A)r.push(1);A[7][14]=0;A.push(ids.map((_,i)=>+(i===7)).concat(0));return A}
function* comb(a,k,i=0,q=[]){if(!k){yield q.slice();return}for(let j=i;j<=a.length-k;j++){q.push(a[j]);yield*comb(a,k-1,j+1,q);q.pop()}}
function* perms(a,q=[]){if(!a.length){yield q.slice();return}for(let i=0;i<a.length;i++){q.push(a[i]);yield*perms(a.slice(0,i).concat(a.slice(i+1)),q);q.pop()}}

const assert=(ok,label)=>{if(!ok) throw Error(label)};
const Aold=old(),C=[...Array(16).keys()],shortu=[];
for(let r=1;r<=7;r++){
 const suffix=Array.from({length:13-r},(_,i)=>i+16);
 for(const c0 of comb(C,r))for(const t of comb(suffix,7-r)){
  const S=c0.concat(t);let lo=0;
  for(const i of S)lo+=Math.abs(S.reduce((z,j)=>z+Aold[i][j],0)-3);
  lo/=2;if(lo>6)continue;
  for(let i=0;i<115&&lo<=6;i++){
   if(S.includes(i))continue;
   let d=0;for(const j of S)d+=Aold[i][j];lo+=Math.min(d,7-d);
  }
  if(lo<=6)shortu.push([lo,S]);
 }
}
assert(shortu.length===10 && shortu.every(([,S])=>Math.max(...S)<16),"necessary masks");

function calc(A,roots=[]){
 let n=A.length,N=1<<n,full=N-1, inA=A[0].map((_,j)=>A.reduce((x,row,i)=>x|row[j]<<i,0)),F=new Float64Array(N*n),H=new Float64Array(N);H[0]=1;
 function go(inA,allow){let f=new Float64Array(N*n);for(let s=1;s<N;s++)for(let x=s;x;x&=x-1){let i=31-Math.clz32(x&-x),t=s^(1<<i);let z=0;if(!t)z=Number(i===allow||allow<0);else for(let y=t&inA[i];y;y&=y-1)z+=f[t*n+31-Math.clz32(y&-y)];f[s*n+i]=z;}return f}
 F=go(inA,-1);for(let s=1;s<N;s++)for(let i=0;i<n;i++)H[s]+=F[s*n+i];
 return [H[full],roots.map(i=>{let f=go(inA,i),R=0;for(let s=1;s<N;s++)if(s>>i&1){let b=0;for(let j=0;j<n;j++)b+=f[s*n+j];R+=b*H[full^s]}return [i,R,F[full*n+i]]})];
}
function flip(A,i,j){A[i][j]^=1;A[j][i]^=1;}
const a=old(16),target=713447,s=shortu,report=[];
for(const [lo,T] of s){
 const O=[...Array(16).keys()].filter(i=>!T.includes(i)), costs=O.map(i=>T.reduce((z,j)=>z+a[i][j],0)), ext=costs.reduce((z,d)=>z+Math.min(d,7-d),0);
 let base=new Set(),outs=new Set(),hit=[],best=1e20,raw=0,ex=0;
 function record(x){outs.add(String(x));let d=x>713447n?x-713447n:713447n-x;if(d<BigInt(best))best=Number(d);if(!d)hit.push(x.toString())}
 for(const order of perms(T.slice(1))){
  const P=[T[0],...order],D=a.map(r=>r.slice());let m=0;
  for(let i=0;i<7;i++)for(let j=i+1;j<7;j++)if(D[P[i]][P[j]]!==+(j-i<=3)){m++;flip(D,P[i],P[j])}
  if(m+ext>6)continue;
  function use(i,c){
    if(i<O.length){const u=O[i],d=costs[i];for(let bit=0;bit<2;bit++){const k=bit?7-d:d;if(c+k+m>6)continue;let flips=[];for(const v of T)if(D[u][v]!==bit){flip(D,u,v);flips.push(v)}use(i+1,c+k);for(const v of flips)flip(D,u,v);}return}
    const rem=6-c-m; if(rem>1)throw Error("more than one leftover");
    raw++;const [h,rs]=calc(D,rem?O:[]);base.add(h);record(BigInt(h));
    if(!rem)return;ex++;
    for(const [u,R,e] of rs){for(let i=0;i<99;i++)record(BigInt(h)+BigInt(R)*(1n<<BigInt(i))-BigInt(i===0?e:0));}
    for(const [u,v] of comb(O,2)){flip(D,u,v);record(BigInt(calc(D)[0]));flip(D,u,v)}
    for(let i=0;i<98;i++)record(BigInt(h)*(1n+(1n<<BigInt(i))));
  }
  use(0,0);
 }
 report.push({T,raw,ex,base:[...base].sort((a,b)=>a-b),best:best===1e20?null:best,hit,near:[...outs].map(BigInt).filter(x=>x<1000000n).map(Number).sort((a,b)=>Math.abs(a-target)-Math.abs(b-target)).slice(0,4)});
}
console.log(report);assert(calc(a)[0]===713435&&calc(sym())[0]===713447,"two original counts");
assert(report.reduce((n,x)=>n+x.raw,0)===14&&report.reduce((n,x)=>n+x.ex,0)===2,"route counts");
assert(report.every(x=>!x.hit.length)&&Math.min(...report.flatMap(x=>x.best===null?[]:[x.best]))===1428,"no hit in six");
console.log("Published 115-site start: no order-seven endpoint at 713447 in six flips.");