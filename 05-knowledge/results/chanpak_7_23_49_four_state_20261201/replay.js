
function row(n,m){let a=Array(n).fill(0),k=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){let rev=j>i+1&&((m>>k++)&1); if(rev)a[j]|=1<<i;else a[i]|=1<<j;}return a}
function H(a,M=(1<<a.length)-1){let n=a.length,d=new Int32Array((M+1)*n);for(let j=0;j<n;j++)if(M>>j&1)d[(1<<j)*n+j]=1;
for(let s=1;s<M;s++)if(!(s&~M))for(let j=0;j<n;j++)if(s>>j&1){let z=d[s*n+j],b=a[j]&M&~s;while(b){let bit=b&-b;b-=bit;d[(s|bit)*n+31-Math.clz32(bit)]+=z;}}
let h=0;for(let j=0;j<n;j++)h+=d[M*n+j];return h}
function can(a,rev=false){let n=a.length,p=[],best=1e9;function visit(m){if(p.length===n){let s=0,k=0;for(let i=0;i<n;i++) for(let j=i+2;j<n;j++) if(a[p[j]]>>p[i]&1)s|=1<<k++;else k++;best=Math.min(best,s);return;}let b=(p.length?a[p.at(-1)]:(1<<n)-1)&~m;while(b){let v=b&-b;b-=v;p.push(31-Math.clz32(v));visit(m|v);p.pop();}}visit(0);return best;}
function flip(a,i,j){let b=a.slice();b[i]^=1<<j;b[j]^=1<<i;return b;}

function add(a,m){let n=a.length;return [...a.map((v,i)=>v+((m>>i&1)?0:1<<n)),m];}
function expand(a,k){let idx=a.flatMap((_,j)=>j===1?Array(k).fill(j):[j]);return idx.map((j,u)=>idx.reduce((m,l,v)=>m+((j===l?u<v:a[j]>>l&1)?1<<v:0),0));}
function cuts(a){let n=a.length,F=(1<<n)-1, Hs=new Int32Array(F+1), W=new Int32Array(n*n), d=new Int32Array((F+1)*n);
Hs[0]=1;
for(let i=0;i<n;i++){d.fill(0);d[(1<<i)*n+i]=1;for(let s=1;s<=F;s++)if(s>>i&1)for(let j=0;j<n;j++){let z=d[s*n+j];if(!z)continue;Hs[s]+=z;let b=a[j]&~s;while(b){let bit=b&-b;b-=bit;d[(s|bit)*n+31-Math.clz32(bit)]+=z;}}}
for(let i=0;i<n;i++){d.fill(0);d[(1<<i)*n+i]=1;for(let s=1;s<=F;s++)if(s>>i&1){let q=s,p=0;while(q){q&=q-1;p^=1;}for(let j=0;j<n;j++){let z=d[s*n+j];if(!z)continue;if(!p)W[i*n+j]+=z*Hs[F^s];let b=a[j]&~s;while(b){let bit=b&-b;b-=bit;d[(s|bit)*n+31-Math.clz32(bit)]+=z;}}}}
return Array.from({length:F+1},(_,m)=>{let h=Hs[F];for(let i=0;i<n;i++)if(m>>i&1)for(let j=0;j<n;j++)if(!(m>>j&1))h+=2*W[i*n+j];return h;});}
function grow(A,B,hi,lo,more){let gen=[],solutions=[],passes=[], stats=[];let visit=(a,b,x,y,ms)=>{let d=ms.length;stats[d]=(stats[d]||0)+1;if(x===hi&&y===lo){solutions.push(ms);if(more(a,b))passes.push(ms);return;}if(a.length>=13)throw Error("depth guard");let u=cuts(a),v=cuts(b);for(let m=1;m<u.length-1;m++)if(u[m]<=hi&&v[m]<=lo)visit(add(a,m),add(b,m),u[m],v[m],[...ms,m]);};visit(A,B,H(A),H(B),[]);return {stats,solutions,passes};}

function eq(a,b){if(JSON.stringify(a)!==JSON.stringify(b))throw Error(JSON.stringify([a,b]));}
function erase(a,v){const ids=a.map((_,i)=>i).filter(i=>i!==v);return ids.map(i=>ids.reduce((m,j,k)=>m+((a[i]>>j&1)<<k),0));}
function F2(a){let f=(1<<a.length)-1,z=0;for(let s=0;s<=f;s++)z+=(s?H(a,s):1)*(f===s?1:H(a,f^s));return z;}
const a=[10,4,9,18,7], b=flip(a,0,4), c=flip(a,3,4), d=flip(c,0,4);
const all=[a,b,c,d,erase(a,4)];
eq(all.map(T=>[H(T),H(expand(T,2))-H(T)]),[[13,12],[11,12],[5,6],[9,10],[5,6]]);
// The marked module has one outgoing site; this remains true in the sevenfold extension.
const J=add(add(a,7),30);
eq([J[1],H(J),H(expand(J,2))-H(J)],[4,91,84]);

let small=[];
for(let n=1;n<=7;n++){const classes=new Set();
  for(let m=0;m<2**((n-1)*(n-2)/2);m++){const T=row(n,m);if(H(T)===49)classes.add(can(T));}
  small.push([...classes].sort((a,b)=>a-b));}
eq(small,[[],[],[],[],[],[],[61,85,91,151,187,293,299]]);
// One apex: strongly connected normalized chain on 2..7 vertices.
let oneApex=[];
for(let n=2;n<=7;n++) for(let a=0;a<2**n;a++)if(!(a&1)&&(a>>(n-1))){
  let h=1;
  for(let t=0;t<n;t++)if(a>>t&1) for(let i=0;i<t;i++)if(!(a>>i&1))h+=2**Math.max(1,t-i-1);
  if(h===49)oneApex.push([n,a]);
}
eq(oneApex,[]);
const U=expand(a,3);
const V=expand(c,3);
eq([H(U),H(V),H(erase(U,6)),F2(U),F2(V)],[49,23,23,872,592]);
eq([F2(a),F2(b)],[104,100]);
// Difference-table check on each normalized root against literal path DP.
for(const T of [a,b,U,V])eq(cuts(T),Array.from({length:1<<T.length},(_,m)=>H(add(T,m))));
eq(grow(a,b,91,77,(A,B)=>H(expand(A,2))===175&&H(expand(B,2))===161),
  {stats:[1,30,296,94],solutions:[[11,62],[30,11]],passes:[]});
eq(grow(U,V,343,161,()=>true),{stats:[1,74,466,416],solutions:[],passes:[]});

console.log('Four switches, square anchor, singleton-removal, sharp order and both capped searches passed.');


function repin(R){let stats=[], successes=[],hist=[0,0,0,0];
 function visit(a,h,ms){stats[ms.length]=(stats[ms.length]||0)+1;
 if(h===343){let p=[],q=[];for(let i=0;i<a.length;i++)for(let j=i+1;j<a.length;j++){let h=H(flip(a,i,j));if(h===161)p.push([i,j]);if(h===329)q.push([i,j]);}hist[+(!!p.length)+2*(!!q.length)]++;if(p.length||q.length)successes.push([ms,p,q]);return;}
 if(a.length>=12)throw Error('depth guard');
 let u=cuts(a);for(let x=1;x<u.length-1;x++)if(u[x]<=343)visit(add(a,x),u[x],[...ms,x]);}
 visit(R,H(R),[]);return {stats,hist,successes};}
eq(repin(U),{stats:[1,102,682,581],hist:[34,0,0,0],successes:[]});
console.log('Single-cap re-marking search passed.');
