// Exact finite CRT means and large-prime row-incidence caps.
const C=[[0,2],[0],[0,6],[0,2,6],[0,4,10]], ps=[2,3,5,7,11], P=2310;
const occ=(a,p)=>new Set(a.map(n=>((n%p)+p)%p)).size;
let tests=0;
for(const A of C)for(const B of C){
  const D=new Map();
  for(const x of A)for(const y of B)D.set(x-y,(D.get(x-y)??0)+1);
  const m=Math.max(...D.values()), d0=Math.max(...D.keys())-Math.min(...D.keys());
  let W=0n;
  for(let h=0;h<P;h++)W+=ps.reduce((u,p)=>u*BigInt(p-occ([...A,...B.map(x=>x+h)],p)),1n);
  if(W!==ps.reduce((u,p)=>u*BigInt((p-occ(A,p))*(p-occ(B,p))),1n))throw Error("CRT mean");
  tests++;
  for(let H=2;H<40;H++)for(const p of [41,43,47,53,59,61,67,71]){
    if(p<=Math.max(H,d0))continue;
    for(const T of [0,37,999983,1000000001]){
      let total=0;
      for(let h=T+1;h<=T+H;h++){
        let j=0;
        for(const [d,v] of D)if((h-d)%p===0)j+=v;
        if(j>m)throw Error("individual cap");
        total+=j;
      }
      if(total>A.length*B.length)throw Error("total cap");
      tests++;
    }
  }
}
console.log(tests+" exact checks");
