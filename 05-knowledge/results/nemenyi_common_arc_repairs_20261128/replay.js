
const pairs=(n)=>Array.from({length:n},(_,i)=>Array.from({length:n-i-1},(_,j)=>[i,i+j+1])).flat();
const rows=(n,m)=>{let a=Array(n).fill(0);for(let [k,[i,j]] of pairs(n).entries()){if(m&(1<<k))a[j]|=1<<i;else a[i]|=1<<j;}return a};
const loc=a=>{let n=a.length;for(let i=0;i<n;i++)for(let [x,y,z] of triples(n))if(![x,y,z].includes(i)){let cyc=bits(a,x,y)==bits(a,y,z)&&bits(a,y,z)==bits(a,z,x);if(cyc&&bits(a,i,x)==bits(a,i,y)&&bits(a,i,y)==bits(a,i,z))return false}return true};
const bits=(a,i,j)=>(a[i]>>j)&1;
const triples=n=>pairs(n).flatMap(([i,j])=>Array.from({length:n-j-1},(_,k)=>[i,j,j+k+1]));
function hp(a){let n=a.length,M=(1<<n)-1,d=Array.from({length:M+1},()=>Array(n).fill(0));for(let i=0;i<n;i++)d[1<<i][i]=1;for(let s=1;s<M;s++) for(let i=0;i<n;i++) if(d[s][i])for(let j=0;j<n;j++)if(!(s>>j&1)&&bits(a,i,j))d[s|1<<j][j]+=d[s][i];return d[M].reduce((a,b)=>a+b,0)}
function strong(a){for(let i=0;i<a.length;i++){let s=1<<i;for(let p=0;p<a.length;p++)for(let j=0;j<a.length;j++)if(s>>j&1)s|=a[j];if(s!==(1<<a.length)-1)return false}return true}
function charts(n){let pp=pairs(n),tau=[1,0,3,2,5,4,...Array.from({length:n-6},(_,i)=>6+i)],orbs=[],ax=[];for(let [k,[i,j]] of pp.entries()){let x=tau[i],y=tau[j], rev=x>y,l=pp.findIndex(([a,b])=>a===Math.min(x,y)&&b===Math.max(x,y));if(l<k)continue;if(l==k&&rev){ax.push(k);continue}orbs.push([k,l,rev]);}return [orbs,ax]}

const f=x=>x===0?0:f(Math.floor(x/2))+(1-x%2)*(Math.floor(x/2)+Math.floor(x/2)%2);
function extend(m,x,y){
  const l=x?x.toString(2).split('').map(Number):[], r=y?y.toString(2).split('').reverse().map(i=>1-Number(i)):[];
  const n=7+l.length+r.length,p=l.length,A=rows(7,m),T=Array(n).fill(0);
  const apex=p+6;
  for(let [i,j] of pairs(n)){
    let dir=i>=p&&j<=apex ? bits(A,i-p,j-p) : j===apex ? 1-l[i] : i===apex ? r[j-apex-1] : 1;
    if(dir)T[i]|=1<<j;else T[j]|=1<<i;
  }return T;
}
const eq=(a,b)=>{if(JSON.stringify(a)!==JSON.stringify(b))throw Error(JSON.stringify([a,b]));};
function profile(A){
  const n=6, full=63, tag=A[6];
  const d=Array.from({length:64},()=>Array(6).fill(0)),g=Array.from({length:64},()=>Array(6).fill(0));
  for(let i=0;i<n;i++){d[1<<i][i]=1;g[1<<i][i]=tag>>i&1;}
  for(let s=1;s<full;s++)for(let i=0;i<n;i++)if(d[s][i])for(let j=0;j<n;j++)if(!(s>>j&1)&&bits(A,i,j)){
    d[s|1<<j][j]+=d[s][i]; g[s|1<<j][j]+=g[s][i];
  }
  const sum=(a)=>a.reduce((x,y)=>x+y,0);
  const H=d.map(sum); H[0]=1;
  const S=g.map(sum),E=d.map(r=>sum(r.map((z,i)=>tag>>i&1?z:0)));
  let q=0,c=0,t=0;
  for(let s=0;s<=full;s++){q+=H[s]*H[full^s];c+=S[s]*H[full^s];if(s)t+=(H[s]-E[s])*H[full^s];}
  return [H[full],q,c,t,E[full],H[full]-S[full],hp(A)];
}
function count(m,x,y){let [h,q,c,t,e,r,k]=profile(rows(7,m));return k+t*x+c*y+q*x*y+h*(f(x)+f(y))+r*(x%2)+e*(y%2);}

function fas(W){
 let n=W.length,F=new Int32Array(1<<n);
 for(let s=1;s<F.length;s++){let v=1e9;for(let i=0;i<n;i++)if(s>>i&1){let t=s^(1<<i),x=F[t];for(let j=0;j<n;j++)if(t>>j&1)x+=W[i][j];v=Math.min(v,x);}F[s]=v}return F.at(-1);
}
function repair(A,blocks,piv,scores=null){
 let b=blocks.map(x=>x.slice());
 let gauge=(scores===null)?A[piv]:scores;
 let W=b.map(xs=>b.map(ys=>xs.reduce((s,x)=>s+ys.reduce((t,y)=>t+(bits(A,x,y)^(gauge>>x&1)^(gauge>>y&1)),0),0)));
 return fas(W)+(scores===null?0:((gauge^A[piv]).toString(2).match(/1/g)||[]).length);
}
const mk=(n,u,v,p)=>[[u,v],...Array.from({length:n},(_,i)=>i).filter(i=>![u,v,p].includes(i)).map(i=>[i])];
function from(A,u,v,p,all=false){const n=A.length,b=mk(n,u,v,p);if(!all)return repair(A,b,p);let g=Infinity;for(let i=0;i<1<<n;i++)if(!(i>>p&1))g=Math.min(g,repair(A,b,p,i));return g;}

function mark(A,p,l=0){
 const b=[[l,l+1],[l+2,l+3],[l+4,l+5],...Array.from({length:A.length},(_,i)=>i).filter(i=>i<l||i>p).map(i=>[i])];
 return repair(A,b,p);
}
function verifyOrder(A,blocks,p,edits){
 let D=new Set(edits.map(([i,j])=>[Math.min(i,j),Math.max(i,j)].join(',')));
 let got=0;
 for(let i=0;i<blocks.length;i++)for(let j=i+1;j<blocks.length;j++)
   for(let u of blocks[i])for(let v of blocks[j]){
     let reverse=D.has([Math.min(u,v),Math.max(u,v)].join(','));
     eq(bits(A,u,v)^bits(A,p,u)^bits(A,p,v)^+reverse,1);
     got+=+reverse;
   }
 eq(got,D.size);
}
for(let [m,u,v] of [[1576,0,1],[1328,0,1],[70818,4,5]]){
 let A=rows(7,m), k=pairs(7).findIndex(([i,j])=>i===u&&j===v),B=rows(7,m^(1<<k));
 let b=Array.from({length:6},(_,i)=>[i]);
 const costs=[hp(A),hp(B),repair(A,b,6),repair(B,b,6),from(A,u,v,6),from(A,u,v,6,true),mark(A,6)];
 console.log('core',m,costs);
 if(m!==70818)eq(costs.slice(2),[1,1,2,2,2]);else eq(costs.slice(2),[3,3,3,3,4]);
}
const n=7,[orbs,ax]=charts(n),mh={},sh={},mixhist={};
const record=(h,x,inc=1)=>{h[x]=(h[x]??0)+inc};
for(let i=0;i<1<<orbs.length;i++){
 let m=0;for(let [k,[l,r,rev]] of orbs.entries()){let e=i>>k&1;m|=e<<l;m|=(e^+rev)<<r;}
 let aa=Array.from({length:8},(_,j)=>rows(n,ax.reduce((u,k,i)=>u|=(j>>i&1)<<k,m)));
 let H=aa.map(hp),mixed=0,used=false;
 for(let u of [0,2,4])for(let v of [0,2,4])if(u<v)mixed+=+(bits(aa[0],u,v)!==bits(aa[0],u,v+1));
 record(mh,mark(aa[0],6));
 for(let j=0;j<8;j++)for(let k=0;k<3;k++){
  let t=j^(1<<k); if(j>=t||Math.abs(H[j]-H[t])!==2)continue;
  used=true;record(sh,from(aa[j],2*k,2*k+1,6));
 }
 if(used)record(mixhist,mixed);
}
eq(mh,{0:48,2:192,4:208,6:64});eq(sh,{2:384,3:384,4:192,5:192});eq(mixhist,{1:48,2:144,3:48});
console.log('mark costs',mh,'literal edge costs',sh,'mixed counts',mixhist);
const A=extend(70818,5,6),p=9;
eq([from(A,7,8,p),mark(A,p,3),hp(A),hp(extend(332962,5,6))],[12,12,11833,11835]);
const order=[[1],[7,8],[5,6],[11],[12],[0],[2],[3,4],[10]];
const edits=[[1,2],[1,3],[1,4],[1,10],[7,6],[8,5],[7,10],[8,10],[5,3],[6,4],[5,10],[6,10]];
for(let m of [70818,332962])verifyOrder(extend(m,5,6),order,p,edits);
eq(edits.flat().includes(0)||edits.flat().includes(12),false);
console.log('odd-order clone template: exact common and marked cost 12');
