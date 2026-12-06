// Exhaustive labeled replay of low odd circumference spectra.
'use strict';
const assert = require('node:assert/strict');
function table(n, codes=Array.from({length:1<<(n*(n-1)/2)},(_,i)=>i)) {
  const pairs = []; for(let b=1;b<n;b++)for(let a=0;a<b;a++)pairs.push([a,b]);
  const out=new Map(), full=(1<<n)-1;
  for(let x of codes){
    const adj=new Uint8Array(n);
    for(let j=0;j<pairs.length;j++){
      const [a,b]=pairs[j]; if((x>>j)&1)adj[a]|=1<<b;else adj[b]|=1<<a;
    }
    let S=1;
    for(let j=0;j<n;j++)for(let a=0;a<n;a++)if((S>>a)&1)S|=adj[a];
    if(S!==full)continue;
    S=1;
    for(let j=0;j<n;j++)for(let a=0;a<n;a++)if(adj[a]&S)S|=1<<a;
    if(S!==full)continue;
    const dp=new Uint16Array((1<<n)*n);
    for(let a=0;a<n;a++)dp[(1<<a)*n+a]=1;
    for(let s=1;s<=full;s++)for(let a=0;a<n;a++)if(dp[s*n+a]){
      let B=adj[a]&~s; while(B){const bit=B&-B; B^=bit; dp[(s|bit)*n+31-Math.clz32(bit)]+=dp[s*n+a];}
    }
    let h=0;for(let a=0;a<n;a++)h+=dp[full*n+a];
    if(!out.has(h))out.set(h,Array.from(adj));
  }
  return [...out].sort((a,b)=>a[0]-b[0]);
}

function pairs(n){const b=[]; for(let j=1;j<n;j++)for(let i=0;i<j;i++)b.push([i,j]);return b;}
function permutations(n){
  const result=[], p=Array.from({length:n},(_,i)=>i);
  function visit(k){ if(k===n){result.push([...p]);return} for(let i=k;i<n;i++){[p[i],p[k]]=[p[k],p[i]];visit(k+1);[p[i],p[k]]=[p[k],p[i]];} }
  visit(0);return result;
}
function next(rep,n){return rep.flatMap(x=>Array.from({length:1<<(n-1)},(_,k)=>x|(k<<((n-1)*(n-2)/2))));}
function reps(codes,n){
 const pp=pairs(n), seen=new Uint8Array(1<<pp.length), out=[];
 const map=permutations(n).map(p=>pp.map(([a,b])=>{const A=p[a],B=p[b],j=Math.max(A,B),i=Math.min(A,B); return ((1<<(j*(j-1)/2+i)) << 1)|(A>B?1:0);}));
 for(const x of codes) if(!seen[x]){
   out.push(x);
   for(const m of map){let y=0;for(let j=0;j<m.length;j++)if(((x>>j)^m[j])&1)y|=m[j]>>1;seen[y]=1;}
 }return out;
}
function grading(n,x){
 const a=new Uint16Array(n);pairs(n).forEach(([i,j],k)=>{if((x>>k)&1)a[i]|=1<<j;else a[j]|=1<<i;});
 const full=(1<<n)-1, cyc=new Uint16Array(full+1);
 function dfs(v,u,m,k){if(k>=3&&k%2&&(a[u]&(1<<v)))cyc[m]++;let E=a[u]&~m&~((1<<v)-1);while(E){let bit=E&-E;E^=bit;dfs(v,31-Math.clz32(bit),m|bit,k+1);}}
 for(let v=0;v<n;v++)dfs(v,v,1<<v,1);
 const pack=Array.from({length:full+1},()=>new Uint32Array((n+1)**2));
 pack[0][0]=1;
 for(let m=1;m<=full;m++){let z=m&-m;pack[m].set(pack[m^z]);for(let s=m;s;s=(s-1)&m)if(s&z&&cyc[s]){
   let k=0;for(let b=s;b;b&=b-1)k++;const shift=(n+1)+((k-1)>>1);
   for(let i=0;i+shift<pack[m].length;i++)pack[m][i+shift]+=cyc[s]*pack[m^s][i];
 }}
 const p=[],q=new Uint32Array(n+1);
 for(let i=0;i<pack[full].length;i++)if(pack[full][i]){let e=i%(n+1),c=Math.floor(i/(n+1)),k=pack[full][i];p.push([c,e,k]);q[e]+=k*(1<<c);}
 return [Array.from(a),p,q.join(",")];
}

const E = [
 [1],[],[3],[5],[9,11,13,15],[15,17,19,23,25,27,29,31,33,37,41,43,45]
];
const prime=x=>x>1&&Array.from({length:Math.floor(Math.sqrt(x))-1},(_,i)=>i+2).every(d=>x%d);
let base=[0], collision;
for(let n=1;n<=8;n++){
 const candidates=next(base,n);
 const out=table(n,candidates), heights=out.map(x=>x[0]);
 if(n<=6)assert.deepEqual(heights,E[n-1]);
 if(n>=7){
  assert.deepEqual(heights.filter(h=>h%7===0&&prime(h/7)).map(h=>h/7),
   n===7?[5,7,11,13,19]:[7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83]);
  assert.equal(heights.includes(63),n===8);
  assert.equal(heights.includes(257),n===8);
 }
 if(n<8){base=reps(candidates,n);assert.equal(base.length,[1,1,1,2,4,12,56,456][n]);}
 if(n<=6){
   const seen=new Map();
   for(const x of base){const v=grading(n,x), old=seen.get(v[2]); if(old&&String(v[1])!==String(old[1])){collision=[old,v]; break;} seen.set(v[2],v);}
   assert.equal(Boolean(collision),n===6);
 }
 console.log(n,heights.length,out.filter(x=>[17,35,49,63,257].includes(x[0])));
}
assert.deepEqual(collision.map(x=>x[1]),[
 [[0,0,1],[1,1,7],[1,2,7],[2,2,2]],[[0,0,1],[1,1,7],[1,2,9],[2,2,1]]
]);
console.log("six-vertex collision",collision);
