function marked(R){
 const out=[];
 for(let x=1;x<=R;x+=2)for(const s of [-1,1]){
  let y=3*x+s,h=0;while(y%2===0){y/=2;h++}
  if(h>=3&&x>y&&x+y>R&&x*x+y*y<=R*R)out.push([y,x]);
 }
 if(new Set(out.flat()).size!==2*out.length)throw Error('matching');
 return out;
}
function compiler(R,pairs){
 let count=0n;
 const chosen=[];
 function order(todo,stack,sign,free){
  if(!todo.length){
   let gain=1n;
   for(const x of free){
    let n=Number(!stack.length || x<stack[0][0]);
    for(let i=1;i<stack.length;i++)n+=Number(stack[i-1][1]<x&&x<stack[i][0]);
    if(stack.length)n+=Number(stack.at(-1)[1]<x);
    gain*=BigInt(n);
   }
   count+=BigInt(sign)*gain;return;
  }
  for(let j=0;j<todo.length;j++){
   const [lo,hi]=todo[j], rest=todo.filter((_,i)=>i!==j);
   for(const [x,y,s] of [[lo,hi,-1],[hi,lo,1]])if(!stack.length||stack.at(-1)[1]<x)order(rest,[...stack,[x,y]],sign*s,free);
  }
 }
 function sub(i){
  if(i===pairs.length){
   const used=new Set(chosen.flat());
   order(chosen,[],1,Array.from({length:R+1},(_,i)=>i).filter(i=>!used.has(i)));return;
  }
  sub(i+1);chosen.push(pairs[i]);sub(i+1);chosen.pop();
 }
 sub(0);return count;
}
function subsetDP(R,pairs){
 const N=R+1,M=1<<N,A=Array.from({length:N},(_,i)=>Array.from({length:N},(_,j)=>i<j));
 for(const [i,j] of pairs){A[i][j]=false;A[j][i]=true}
 const D=new Float64Array(N*M);
 for(let i=0;i<N;i++)D[(1<<i)*N+i]=1;
 for(let m=1;m<M;m++)for(let i=0;i<N;i++)if(D[m*N+i])for(let j=0;j<N;j++)if(!(m&(1<<j))&&A[i][j])D[(m|(1<<j))*N+j]+=D[m*N+i];
 return BigInt(D.subarray((M-1)*N).reduce((a,b)=>a+b,0));
}
for(let R=1;R<=16;R++)if(compiler(R,marked(R))!==subsetDP(R,marked(R)))throw Error(R);
for(const p of [[[0,3],[1,4]],[[0,4],[1,3]],[[0,2],[3,5]],[[0,7],[1,6],[2,4]],[[2,7],[0,4],[3,8]]])if(compiler(8,p)!==subsetDP(8,p))throw Error(JSON.stringify(p));
for(const [R,m] of [[144,7],[1440,57]])if(marked(R).length!==m)throw Error(R);
console.log('21 path checks and both marked radii passed');
