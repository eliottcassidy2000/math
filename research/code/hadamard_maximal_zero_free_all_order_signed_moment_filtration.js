function check(p,orders,cols){
 const n=cols.length,N=2**n,G=orders.reduce((a,b)=>a*b,1);
 if(n!==orders.reduce((a,b)=>a+b-1,0))throw Error("not maximal length");
 const coords=i=>orders.map(q=>{let a=i%q;i=Math.floor(i/q);return a});
 const add=(a,b)=>{let out=0,mul=1;for(let q of orders){out+=mul*((a+b)%q);mul*=q;a=Math.floor(a/q);b=Math.floor(b/q)}return out};
 const sum=new Uint32Array(N),wt=new Uint8Array(N);let zero=0;
 for(let x=1;x<N;x++){let bit=x&-x,j=31-Math.clz32(bit);sum[x]=add(sum[x^bit],cols[j]);wt[x]=wt[x^bit]+1;if(!sum[x])zero++}
 if(zero)throw Error("not zero free");
 const max=Math.max(...orders)/p, hashes=Array.from({length:max+1},()=>new Map), rev=hashes.map(()=>new Map);
 for(let g=0;g<G;g++){
  const M=new Int32Array(N);
  for(let x=0;x<N;x++)if(sum[x]===g)M[x]=wt[x]%2?p-1:1;
  for(let i=0;i<n;i++)for(let x=0;x<N;x++)if(!(x>>i&1))M[x]=(M[x]+M[x|1<<i])%p;
  if(M[0]!==1)throw Error("zeroth");
  let layers=Array.from({length:max+1},()=>[]);
  for(let x=0;x<N;x++)if(wt[x]<=max)layers[wt[x]].push(M[x]);
  let key="";
  for(let k=0;k<=max;k++){key+="|"+layers[k].join(",");let pwr=1;while(pwr<=k)pwr*=p;let residue=coords(g).map(a=>a%pwr).join(",");
   if(hashes[k].has(key)&&hashes[k].get(key)!==residue)throw Error("loss "+k);
   if(rev[k].has(residue)&&rev[k].get(residue)!==key)throw Error("excess "+k);
   hashes[k].set(key,residue);rev[k].set(residue,key);
  }
 }
 return {p,orders,n,capacities:hashes.map(h=>h.size)};
}
function standard(q){const cols=[];let u=1;for(let a of q){for(let j=1;j<a;j++)cols.push(u);u*=a;}return cols}

for(let [p,G,T] of [[2,[4,4],standard([4,4])],[2,[8,8],standard([8,8])],[2,[8,4],standard([8,4])],[2,[4,4],[1,1,1,4,5,7]],[3,[3,9],standard([3,9])],[3,[3,3,3],[25,17,13,24,25,18]],[5,[5,5],[23,23,1,17,23,10,24,23]]])console.log(check(p,G,T))