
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
eq(profile(rows(7,70818)),[29,320,135,219,7,15,139]);
eq(profile(rows(7,332962)),[29,320,138,216,8,14,139]);
function chk([n,m,q,x,y,a,b]){
  let A=extend(m,x,y),B=extend(q,x,y);eq(A.length,n);eq([hp(A),hp(B)],[a,b]);eq([count(m,x,y),count(q,x,y)],[a,b]);
  eq([strong(A),strong(B)],[true,true]);let ds=pairs(n).filter(([i,j])=>bits(A,i,j)!==bits(B,i,j));eq(ds.length,1);
  let p=x?x.toString(2).length:0,tau=i=>i>=p&&i<p+6?p+((i-p)^1):i;
  eq(tau(ds[0][0]),ds[0][1]);
  for(let [i,j] of pairs(n))if(tau(i)!==j)for(let C of [A,B])eq(bits(C,i,j),bits(C,tau(i),tau(j)));
  console.log(n,x,y,a,b);
}
for(let row of [[7,1576,1577,0,0,131,133],[8,1576,1577,0,1,259,261],[9,71406,333550,0,2,275,277],[11,71406,333550,1,4,1941,1939]])chk(row);
for(let j of [1,2,3,4,5]){let x=2*j-1,y=2*j,n=7+x.toString(2).length+y.toString(2).length,a=count(70818,x,y);chk([n,70818,332962,x,y,a,a+2]);}
eq([count(70818,2745,2746),count(332962,2745,2746)],[2413139851,2413139853]);
for(let n of [6,7,8]){
  let [orbs,ax]=charts(n),hist={}; for(let i=0;i<1<<orbs.length;i++){
    let m=0; for(let [k,[l,r,rev]] of orbs.entries()){let e=i>>k&1;m|=e<<l;m|=(e^+rev)<<r;}
    let aa=Array.from({length:8},(_,j)=>rows(n,ax.reduce((u,k,i)=>u|=(j>>i&1)<<k,m)));
    let L=aa.filter(a=>{let n=a.length,S=a[0],deg=[];for(let i=1;i<n;i++){let g=0;for(let j=1;j<n;j++)if(i!==j)g+=bits(a,i,j)^bits([S],0,i)^bits([S],0,j);deg.push(g)}const real=new Set(deg).size===n-1;eq(real,loc(a));return real;});eq(L.length===0||L.length===8,true); if(!L.length)continue;
    let N=new Set(L.map(hp));if(n>6)eq(N.size,1);else for(let a of N)for(let b of N)eq(Math.abs(a-b)===2,false);
    let key=n===6?[...N].sort((a,b)=>a-b).join('/'):N.size;hist[key]=(hist[key]??0)+1;
  } console.log('local chart census',n,hist);
}
