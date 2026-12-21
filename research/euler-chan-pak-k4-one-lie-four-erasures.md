# K4: one silent lie and four announced erasures in exactly fourteen reads

The [mixed-fault sphere-optimal K4 policy](https://github.com/eliottcassidy2000/math/blob/856580b23df3bf9f2b63820c4fda79e7bc308f94/research/chan-pak-k4-one-silent-lie-three-announced-erasures-exact.md) was verified there through three erasures. The same deterministic policy succeeds with four and still never rereads a physical mask. I verified every branch, including the unchanged-candidate erasure branches.

Four immediate erasures reduce any thirteen-attempt policy to a nine-bit decision tree. For each of 64 labeled cores, nine attempts under up to one silent lie give ten distinct consistent transcripts (pad terminal decisions if necessary). Those 640 transcripts cannot fit in 512 leaves. Hence fourteen is optimal.

To replay, prepend the original [193-mask truth table](https://github.com/eliottcassidy2000/math/blob/6ff370b0285bd5bd3bfaabbe3f354adf4620346f/research/euler-k4-strong-border-six-adaptive-reads.md) in original construction order as `A_bank`. The complementary-column normalization uses one physical representative for each of 186 nonconstant columns. Both ordinary branches carry the proper one-lie state. The erasure branch spends an attempt and marks its mask used but does not alter either layer.

```js
const all=(1n<<64n)-1n,uniq=new Map();
for(let [q,b0] of A_bank){
 let b=(b0&1n)?all^b0:b0;
 if(b&&!uniq.has(b))uniq.set(b,q);
}
const D=[...uniq].map(([b,q])=>({b,q}));
const pop=new Uint8Array(65536);
for(let i=1;i<pop.length;i++)pop[i]=pop[i>>1]+(i&1);
function pc(x){const l=Number(x&0xffffffffn),h=Number(x>>32n);
return pop[l&65535]+pop[l>>>16]+pop[h&65535]+pop[h>>>16];}
function vol(a,b,r){return (r+1)*pc(a)+pc(b)}
function replay(E){
 let nodes=0;
 function walk(a,b,t,s,used){
  nodes++;
  if(pc(a|b)<=1)return true;
  const r=t-s;
  if(r<=0||vol(a,b,r)>2**r)return false;
  let C=[];
  for(let i=0;i<D.length;i++)if(!(used>>BigInt(i)&1n)){
   const q=D[i].b,z=all^q,a0=a&z,a1=a&q,b0=(b&z)|a1,b1=(b&q)|a0;
   const w0=vol(a0,b0,r-1),w1=vol(a1,b1,r-1),max=Math.max(w0,w1);
   if(max<=2**(r-1))C.push({i,a0,a1,b0,b1,max});
  }
  C.sort((x,y)=>x.max-y.max||Math.max(pc(x.a0|x.b0),pc(x.a1|x.b1))-Math.max(pc(y.a0|y.b0),pc(y.a1|y.b1)));
  if(!C.length)return false;
  const c=C[0],u=used|1n<<BigInt(c.i);
  return (!s||walk(a,b,t-1,s-1,u))&&walk(c.a0,c.b0,t-1,s,u)&&walk(c.a1,c.b1,t-1,s,u);
 }
 return {ok:walk(all,0n,10+E,E,0n),nodes};
}

if(D.length!==186||!replay(4).ok)throw Error("four erasures");
```

Four erasures and one unannounced flip are distinct faults. The result concerns adaptive reads of a specified tournament family, not a rank-distance claim or a realization theorem.
