// node. Brute-force supplementary sign subsets on a named first-tie ray.
const mod=(x,m)=>(x%m+m)%m;
function greedy(A,x,L,lo=1,hi=Infinity){
 let left=Math.floor((x-lo)/L), right=Math.floor((hi-x)/L),count=0,free=0;
 for(let j=0;j<A.length-1;j++){
  const d=Math.abs(x-A[j]),neg=x<A[j],r=neg?right:left;
  if(d===0)throw Error("not first tie");
  const align=(2*d)%L===0, take=align&&r>=2*d/L;
  if(take)count++;
  if(!align)free++;
  const u=Math.min(r,align&&!take?Math.floor(d/L):Math.ceil(d/L)-1);
  if(neg){right=left;left=u;}else left=u;
  x=d;
 }
 return [count,free];
}
function traj(A,x){const a=[x];for(let q of A){x=Math.abs(x-q);a.push(x);}return a;}
function brute(A,x,L){
 const b=traj(A,x), masks=[];
 let max=A.reduce((a,v)=>a+v,0);
 for(let y=1;y<=max;y++)if(y!==x&&mod(y-x,L)===0){
  const v=traj(A,y);
  if(v.slice(1).some((z,i)=>mod(z-b[i+1],L)!==0)||v.at(-1)!==0)continue;
  let m=0; A.slice(0,-1).forEach((a,i)=>{if(Math.sign(v[i]-a)!==Math.sign(b[i]-a))m|=1<<i;});masks.push(m);
 }
 let best=Infinity;
 for(let m=0;m<1<<(A.length-1);m++)if(masks.every(v=>(v&m)!==0))best=Math.min(best,m.toString(2).replaceAll("0","").length);
 return best;
}
let seed=3,checks=0;
const rand=n=>((seed=(Math.imul(seed,1664525)+1013904223)>>>0)>>>8)%n;
for(let k=0;k<120000;k++){
 let x=1+rand(35),u=x,L=1+rand(20),A=[],n=rand(7);
 for(let j=0;j<n&&u!==0;j++){let a=rand(50);A.push(a);u=Math.abs(u-a);}
 if(u===0)continue;
 A.push(u);const g=greedy(A,x,L)[0],b=brute(A,x,L);
 if(g!==b)throw Error(JSON.stringify({A,x,L,g,b}));checks++;
}
const counter=greedy([4,8,4,2],2,8);
if(counter[0]!==0)throw Error("residue example");
console.log({checks,counter});
