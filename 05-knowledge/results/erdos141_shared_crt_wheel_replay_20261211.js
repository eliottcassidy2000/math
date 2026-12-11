// Run with node. Assertions verify cutoffs for s=2 through s=7.
const primes=Array.from({length:200},(_,i)=>i).filter(i=>i>=13&&Array.from({length:Math.floor(Math.sqrt(i))-1},(_,k)=>k+2).every(k=>i%k));
function wheel(s,B,max=1e6){
 let rad=1;for(const p of primes)if(s%p===0)rad*=p;let c=s/rad,U=[];for(let i=1;i<10*c;i++)if(i%c)U.push(i);
 const ps=primes.filter(p=>p<=B&&s%p), small=ps.filter(p=>p<10*c),free=ps.filter(p=>p>=10*c);
 const pop=x=>{let a=0;for(;x;x&=x-1n)a++;return a};const by=U.map(()=>[]), opts=small.map((p,j)=>{const f=new Set(Array.from({length:11},(_,k)=>k*c%p));let m=Array(p).fill(0n);
 for(let k=0;k<U.length;k++){let x=U[k]%p;if(!f.has(x)){m[x]|=1n<<BigInt(k);by[k].push([j,x])}}return m});
 const all=(1n<<BigInt(U.length))-1n, memo=new Set();let nodes=0;
 function dfs(mask,used,left){
  if(++nodes>max)throw 'cap';
  if(pop(mask)<=left){let ans=[];for(let k=0;k<U.length;k++)if((mask>>BigInt(k))&1n)ans.push([free[left-- -1],U[k]]);return ans;}
  const key=mask+'/'+used+'/'+left;if(memo.has(key))return null;
  let cap=left;for(let j=0;j<small.length;j++)if(!(used>>BigInt(j)&1n)){let hi=0;for(let m of opts[j])hi=Math.max(hi,pop(mask&m));cap+=hi;}if(cap<pop(mask)){memo.add(key);return null;}
  let pick=[], kBest=-1, best=Infinity, gain=-1;
  for(let k=0;k<U.length;k++)if(mask>>BigInt(k)&1n){const p=by[k].filter(([j,x])=>!(used>>BigInt(j)&1n)).map(([j,x])=>[j,x,pop(mask&opts[j][x])]);const g=p.reduce((a,b)=>a+b[2],0);if(p.length<best||p.length===best&&g>gain){pick=p;kBest=k;best=p.length;gain=g;if(!best)break;}}
  pick.sort((a,b)=>b[2]-a[2]);for(const [j,x] of pick){const more=dfs(mask&~opts[j][x],used|(1n<<BigInt(j)),left);if(more)return [[small[j],x],...more];}
  if(left){const more=dfs(mask&~(1n<<BigInt(kBest)),used,left-1);if(more)return [[free[left-1], U[kBest]],...more];}
  memo.add(key);return null;
 }
 const ans=dfs(all,0n,free.length);if(ans){
 const m=new Map(ans);if(m.size!==ans.length||U.some(t=>!ans.some(([p,x])=>((t-x)%p)===0))||ans.some(([p,x])=>Array.from({length:11},(_,j)=>(j*c-x)%p).includes(0)))throw Error('bad certificate');
 }
 return {ans,nodes,c};
}
const expected=[47,73,103,127,157,179];
for(let s=2;s<=7;s++){const B=expected[s-2],back=primes[primes.indexOf(B)-1];const no=wheel(s,back),yes=wheel(s,B);if(no.ans||!yes.ans)throw Error('cutoff '+s);console.log({s,B,noNodes:no.nodes,yesNodes:yes.nodes,witness:yes.ans});}
