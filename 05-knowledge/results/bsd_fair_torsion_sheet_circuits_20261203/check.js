// Node.js; no dependencies.
const assert=(x,m)=>{if(!x)throw Error(m)};
const eq=(x,y)=>JSON.stringify(x)===JSON.stringify(y);
function census(p){
  const mod=x=>(x%p+p)%p;
  const chi=new Int8Array(p).fill(-1); chi[0]=0;
  for(let i=1;i<p;i++)chi[mod(i*i)]=1;
  const inv=[];for(let i=1;i<p;i++)for(let j=1;j<p;j++)if(mod(i*j)===1)inv[i]=j;
  const make=([a,b,c,d])=>Array.from({length:p+1},(_,i)=>{
    const x=i===p?b:mod(a+b*i), y=i===p?d:mod(c+d*i);
    return x?[mod(y*inv[x]),+(chi[x]<0)]:[p,+(chi[y]<0)];
  });
  const actions=[[1,1,0,1],[1,0,1,1]].map(make);
  const N=1<<(p+1),used=new Uint8Array(N), histogram={};
  for(let w=0;w<N;w++){
    if(used[w])continue;
    used[w]=1; const q=[w];
    for(let r=0;r<q.length;r++)for(const g of actions){
      let v=0;for(let i=0;i<=p;i++)v|=((q[r]>>i&1)^g[i][1])<<g[i][0];
      if(!used[v]){used[v]=1;q.push(v);}
    }
    histogram[q.length]=(histogram[q.length]??0)+1;
  }
  return histogram;
}
assert(eq(census(3),{8:2}),"ell=3");
assert(eq(census(7),{16:2,112:2}),"ell=7");
assert(eq(census(11),{24:2,264:2,440:2,1320:2}),"ell=11");
assert(eq(census(19),{40:2,760:2,1368:2,2280:20,6840:146}),"ell=19");
function points(d,p){
  let n=1;for(let x=0;x<p;x++)for(let y=0;y<p;y++)if((y*y-x*x*x+d*d*x)%p===0)n++;
  return n;
}
assert(points(1,13)===8&&points(5,13)===20,"quadratic twist sign");
console.log("Four full completion orbit censuses and the exact twist trace test: PASS");
