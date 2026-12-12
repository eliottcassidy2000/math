// Independent finite audit of the bipartite strong-six-cycle/two-overlap equivalence.
// No dependencies. Run with Node.js. This does not test the asymptotic #584 theorem.
function audit(a,b){
 const M=a*b,edges=Array.from({length:M},(_,i)=>[Math.floor(i/b),i%b]);
 const cm=Array.from({length:M},()=>Array.from({length:M},()=>new Set()));
 const put=cyc=>{
  let x=0;for(const e of cyc)x|=(1<<e);
  for(const i of cyc)for(const j of cyc)if(i<j){
   const [p,q]=edges[i],[r,s]=edges[j];
   if(cyc.length===4||(p!==r&&q!==s))cm[i][j].add(x);
  }
 };
 function perm(n,k,P=[],out=[]){
  if(P.length===k){out.push(P);return out;}
  for(let i=0;i<n;i++)if(!P.includes(i))perm(n,k,[...P,i],out);
  return out;
 }
 for(const k of [2,3])for(const I of perm(a,k))for(const J of perm(b,k))
  put(I.flatMap((i,j)=>[i*b+J[j],I[(j+1)%k]*b+J[j]]));
 const paths=cm.map(row=>row.map(set=>[...set]));
 const pop=x=>{let c=0;for(;x;x&=x-1)c++;return c;};
 let strong=0,oneSideOnly=0;
 for(let h=0;h<(1<<M);h++){
  const L=Array(a).fill(0),R=Array(b).fill(0),present=[];
  for(let e=0;e<M;e++)if(h&(1<<e)){
   const [i,j]=edges[e];L[i]|=(1<<j);R[j]|=(1<<i);present.push(e);
  }
  const pass=V=>V.every((x,i)=>!x||V.slice(i+1).every(y=>!y||pop(x&y)>=2));
  const p=pass(L),q=pass(R);
  if(p!==q)oneSideOnly++;
  const direct=present.every((x,i)=>present.slice(i+1).every(y=>paths[x][y].some(z=>(z&h)===z)));
  if(direct!==(p&&q))throw Error([a,b,h]);
  if(direct)strong++;
 }
 return {left:a,right:b,boards:1<<M,strong,oneSideOnly};
}
const output=[[3,3],[3,4],[4,4]].map(([a,b])=>audit(a,b));
if(output.map(x=>x.strong).join()!=="35,123,958") throw Error("count");
console.log(JSON.stringify(output,null,2));
