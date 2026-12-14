// Proof: research/gilbreath_overlapping_wheel_spans_cycle_inverse_20261214.md
const mod=(x,W)=>(x%W+W)%W;
function edges(d,r,W,sp,a){
  let E=[];
  const P=[0];for(const x of r)P.push(P.at(-1)+x);
  for(let j=0;j<d.length;j++){
    E.push([j,j+1,Math.floor((a-r[j])/W),1],
           [j+1,j,Math.floor((a+r[j])/W),1],
           [j+1,j,Math.floor((d[j]+r[j]-1)/W),0]);
  }
  for(const [i,j,L,U] of sp){
    if(U<Infinity)E.push([i,j,Math.floor((U-P[j]+P[i])/W),0]);
    if(L>-Infinity)E.push([j,i,-Math.ceil((L-P[j]+P[i])/W),0]);
  }return E;
}
function firstSector(n,E){
  let q=0;
  for(let v=0;v<n;v++){
    let D=Array.from({length:n},()=>Array(n+1).fill(Infinity));D[v][0]=0;
    for(let len=1;len<=n;len++){
      let F=Array.from({length:n},()=>Array(n+1).fill(Infinity));
      for(const [a,b,c,s] of E)for(let j=0;j<=len-s;j++)
        F[b][j+s]=Math.min(F[b][j+s],D[a][j]+c);
      D=F;
      for(let j=0;j<=len;j++)if(D[v][j]<0){
        if(j===0)return Infinity;
        q=Math.max(q,Math.ceil(-D[v][j]/j));
      }
    }
  }
  return q;
}
function first(d,r,W,sp,a=W-1){return firstSector(d.length+1,edges(d,r,W,sp,a));}
function brute(d,r,W,sp,limit,a=W-1){
 for(let q=0;q<=limit;q++){
  let k=W*q+a,P=[0];
  function rec(j){
   if(j===d.length)return true;
   let l=Math.max(-k,1-d[j]);l+=mod(r[j]-l,W);
   for(let x=l;x<=k;x+=W){
    P[j+1]=P[j]+x;
    if(sp.every(([a,b,L,U])=>b!==j+1||(L<=P[b]-P[a]&&P[b]-P[a]<=U))&&rec(j+1))return true;
   }
   return false;
  }
  if(rec(0))return q;
 }
 return Infinity;
}
let seed=11235;const R=n=>(((seed=(Math.imul(seed,1664525)+1013904223)>>>0)>>>8)%n);
for(let j=0;j<2048;j++){
 const n=2+R(4),W=[3,5,7][R(3)],d=Array.from({length:n},()=>1+R(20)),r=d.map(()=>R(W)),sp=[];
 for(let k=0;k<1+R(5);k++){
  let a=R(n),b=a+1+R(n-a),L=R(33)-16,U=L+R(15);
  sp.push([a,b,L,U]);
 }
 const a=R(W),t=first(d,r,W,sp,a), lim=t<Infinity?t+1:5, b=brute(d,r,W,sp,lim,a);
 if(t!==b)throw Error(JSON.stringify({d,r,W,sp,t,b}));
}
const s=[[0,2,12,Infinity],[1,3,-Infinity,-12]];
console.log(2048,[s.slice(0,1),s.slice(1),s].map(x=>first([15,15,15],[0,0,0],3,x)));
// Exact quarter-grid replay of shared-phase rounding.
for(let t=0;t<4096;t++){
 const n=2+R(8), z=[0,...Array.from({length:n-1},()=>R(101)-50)];
 const w=Array.from({length:n},()=>R(21)-10), E=[];
 for(let s=0;s<2*n;s++){const i=R(n),j=R(n);E.push([i,j,Math.ceil((z[j]-z[i])/4)+R(3)]);}
 const tot=Array(n).fill(0),scores=[];
 for(let th=0;th<4;th++){
  const y=z.map(x=>Math.floor((x+th)/4));
  if(y[0]!==0||!E.every(([i,j,c])=>y[j]-y[i]<=c))throw Error("lost an edge");
  y.forEach((v,i)=>tot[i]+=v);
  scores.push(y.reduce((s,v,i)=>s+v*w[i],0));
 }
 if(tot.some((v,i)=>v!==z[i])||4*Math.max(...scores)<z.reduce((s,v,i)=>s+v*w[i],0))throw Error("lost signed score");
}
console.log(4096);
