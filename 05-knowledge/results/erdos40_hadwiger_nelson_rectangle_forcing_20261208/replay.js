function test(s,p){
const m=s*s,S=Array.from({length:m},(_,i)=>2*p*i+(i*i)%p);
const M=8*p*p,N=16*p**4,H=Math.floor(Math.sqrt(N));let A=[];
for(let j=0;j<m;j++)for(let i=0;i<m;i++) A.push({v:1+S[i]+M*S[j],i,j});
const sum=new Map(),diff=new Map();
for(let i=0;i<A.length;i++)for(let j=i;j<A.length;j++){
 const k=A[i].v+A[j].v;sum.set(k,(sum.get(k)??0)+1);
 const d=A[j].v-A[i].v;if(i===j||d>H)continue;
 if(A[i].j!==A[j].j)throw Error('short gap crossed rows');
 if(!diff.has(d))diff.set(d,[]);diff.get(d).push([A[i],A[j]]);
}
if(Math.max(...sum.values())!==2)throw Error('cap not 2');
const color=({i,j})=>((i%s)-Math.floor(j/s)*Math.floor(i/s)-(j%s))%s;
const c=x=>(color(x)+s)%s;
let rect=0;for(const pairs of diff.values())for(let i=0;i<pairs.length;i++)for(let j=i+1;j<pairs.length;j++){
 const [a,b]=pairs[i], [d,e]=pairs[j];rect++;
 if(a.i!==d.i||b.i!==e.i||a.j!==b.j||d.j!==e.j||a.j===d.j)throw Error('not a rectangle');
 if(c(a)===c(b)&&c(a)===c(d)&&c(a)===c(e))throw Error('bad coloring');
}
if(rect!==(m*(m-1)/2)**2)throw Error('missing rectangle');
console.log({s,p,board:N,points:A.length,rectangles:rect,maxRepresentations:2,colors:s});
}
test(2,5);test(3,11);test(5,29);
