// Exact thirteen-read rank-five two-error frontier. Pair with the through-32 replay.
// Exhaustive two-error marked rank-five circuit banks of physical order at most 32.
const pop=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
const bit=x=>31-Math.clz32(x&-x);
function graphs(ds,fn){
 const n=ds.length,A=Array(n).fill(0),r=ds.slice();
 function stage(i){if(i===n){fn(A.slice());return;}
  if(r[i]<0)return;
  let cells=new Map();
  for(let j=i+1;j<n;j++)if(r[j]>0){
   let key=(ds[j]<<n)+A[j];
   if(!cells.has(key))cells.set(key,[]);
   cells.get(key).push(j);
  }
  const cs=[...cells.values()],k=r[i];
  function take(q,left,mask){
   if(q===cs.length){if(left!==0)return;
    const prev=A[i];A[i]|=mask;r[i]=0;
    for(let x=mask;x;x&=x-1){let j=bit(x);A[j]|=1<<i;r[j]--;}
    stage(i+1);
    for(let x=mask;x;x&=x-1){let j=bit(x);A[j]^=1<<i;r[j]++;}
    r[i]=k;A[i]=prev;return;}
   let a=cs[q];
   for(let m=0,j=0;j<=Math.min(left,a.length);j++){take(q+1,left-j,mask|m);m|=1<<a[j];}
  }
  take(0,k,0);
 }
 stage(0);
}
function connected(A,s){let Q=s&-s,V=Q;while(Q){let i=bit(Q);Q&=Q-1;let R=A[i]&s&~V;V|=R;Q|=R;}return V===s;}
// Return the induced connected cycles in cycle-space coordinates.
// Restriction to the edges outside a spanning tree is an isomorphism.
function induced(A){
 const n=A.length,S=(1<<n)-1;if(!connected(A,S))return null;
 const E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(A[i]>>j&1)E.push([i,j]);
 const par=Array.from({length:n},(_,i)=>i);
 function find(x){return par[x]===x?x:find(par[x]);}
 const C=[];
 for(const [i,j] of E){const u=find(i),v=find(j);if(u===v)C.push([i,j]);else par[u]=v;}
 const R=[];
 for(let s=1;s<=S;s++){
  if(pop(s)<3)continue;
  let legal=true;for(let x=s;x;x&=x-1)if(pop(A[bit(x)]&s)!==2){legal=false;break;}
  if(!legal||!connected(A,s))continue;
  let c=0;C.forEach(([i,j],k)=>{if(s>>i&1&&s>>j&1)c|=1<<k;});
  if(!c||R.some(([j])=>j===c))throw Error("cycle coordinate map");
  let m=0;E.forEach(([i,j],k)=>{if(s>>i&1&&s>>j&1)m|=1<<k;});R.push([c,m]);
 }
 return {R,E,beta:C.length};
}

const cases=[[[2,...Array(10).fill(3)],()=>true],
 [[1,2,...Array(9).fill(3)],A=>!!(A[0]&2)],
 [[2,2,2,...Array(8).fill(3)],A=>!!((A[0]&6)||(A[1]&4))]];
const stats=[];
for(const [ds,affordable] of cases){
 let nC=0,n34=0,checked=0,pass=0;
 graphs(ds,A=>{
  if(!connected(A,2047))return;nC++;
  if(!affordable(A))return;n34++;
  const {R,beta}=induced(A);
  for(let w=beta===5?0:1;w<(beta===5?1:1<<beta);w++){
   checked++;
   const rows=R.filter(([c])=>!(pop(c&w)&1)),values=[];
   for(let x=1;x<1<<beta;x++)if(!w||!(x>>(31-Math.clz32(w))&1))
     values.push([x,rows.reduce((t,[c])=>t+(pop(c&x)&1),0)]);
   if(values.length!==31)throw Error("dual representatives");
   if(Math.min(...values.map(([,v])=>v))<5)continue;
   pass++;
   if(rows.length!==14||rows.some(([c])=>!values.some(([x,v])=>v===5&&(pop(c&x)&1))))
     throw Error("unexpected passing span or inessential read");
  }
 });
 stats.push([nC,n34,checked,pass]);
}
const expected=[[283,283,17829,3],[311,29,29,0],[2976,828,828,9]];
if(JSON.stringify(stats)!==JSON.stringify(expected))throw Error(JSON.stringify(stats));
const E=[[0,3],[0,4],[1,3],[1,5],[2,4],[2,5],[3,6],[4,7],[5,8],[6,9],[6,10],[7,9],[7,10],[8,9],[8,10]],reads=[2812,9036,9075,10672,10639,5315,17740,17779,20912,20879,7680,26112,30720];
const A=Array(11).fill(0);for(const [i,j] of E){A[i]|=1<<j;A[j]|=1<<i;}
const low=A.map((x,i)=>pop(x)<=2?i:-1).filter(i=>i>=0);
if(low.length!==3||low.some(i=>pop(A[i])!==2||low.some(j=>A[i]>>j&1))||6*11-2*E.length!==36)
 throw Error("price");
const allowed=new Set(induced(A).R.map(([,m])=>m));
if(reads.length!==13||new Set(reads).size!==13||reads.some(m=>!allowed.has(m)))throw Error("reads");
const C=new Set();for(let x=0;x<1<<E.length;x++)C.add(reads.reduce((v,m,j)=>v|((pop(x&m)&1)<<j),0));
const profile=Array(14).fill(0);for(const x of C)profile[pop(x)]++;
if(JSON.stringify(profile)!==JSON.stringify([1,0,0,0,0,8,8,4,7,4,0,0,0,0]))throw Error("profile");
console.log({stats,price:36,profile});
