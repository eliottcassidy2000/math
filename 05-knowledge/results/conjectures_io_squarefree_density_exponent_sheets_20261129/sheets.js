"use strict";
function bank(P,ds){
  let rows=[],L=1;const gcd=(a,b)=>b?gcd(b,a%b):a;
  for(const p of P){
    let a=1,seq=[];
    do{seq.push(a);a=2*a%p;}while(a!==1);
    L=L/gcd(L,seq.length)*seq.length;rows.push({p,seq});
  }
  const pairs=ds.flatMap(d=>Array.from({length:L},(_,a)=>[a,(a+d)%L]));
  for(const r of rows){
    r.mask=Array(r.p).fill(0n);
    r.value=pairs.map(([a,b],i)=>{
      const t=(r.seq[a%r.seq.length]+r.seq[b%r.seq.length])%r.p;
      r.mask[t]|=1n<<BigInt(i);return t;
    });
  }
  const m=pairs.length,full=(1n<<BigInt(m))-1n;
  let nodes=0;const seen=new Map();
  function visit(left,covered){
    nodes++;
    if(covered===full)return [];
    if(!left)return null;
    const mem=seen.get(left)??new Set();
    if(mem.has(covered))return null;
    const u=full^covered;
    const i=(u&-u).toString(2).length-1;
    for(let rem=left;rem;rem&=rem-1){
      const b=rem&-rem, h=31-Math.clz32(b), row=rows[h], c=row.value[i];
      const t=visit(left^b,covered|row.mask[c]);
      if(t)return [[row.p,c],...t];
    }
    mem.add(covered);seen.set(left,mem);
    return null;
  }
  const witness=visit((1<<rows.length)-1,0n);
  return {P,L,m,ds,nodes,witness};
}
const P=[3,5,7,13,17,241], Q=[...P,97,257,11,73];
for(const B of [P,Q]){
  const diagonal=bank(B,[0]), both=bank(B,[0,1]);
  if(diagonal.witness===null || both.witness!==null)throw Error("unexpected cover status");
  console.log(diagonal);console.log(both);
}
