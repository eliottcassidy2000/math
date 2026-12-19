# Gilbreath residue closure has real holes, but the endpoint budget is unchanged

The [73-read positive-source closure](https://github.com/eliottcassidy2000/math/blob/4d29655a078637805eb4ca12fd3144eeae93c32c/research/gauss-gilbreath-positive-source-closure-73-reads.md) takes a hull of the possible signed updates at each gate. Replace the hull by complete single-cell domains at cap 36 and fixed mod-8 colors. A domain then uses at most five bits. Start source color zero at 8. At each gate test all admissible input pairs, retain an output only if its literal absolute difference is in the third domain, and delete any endpoint of the triple that has no such support. Requeue precisely the incident gates when a domain changes. This enforces exact single-gate support, not exact joint support across several gates.

| Depth | Holes anywhere (domains with internal omissions) | Source domains with holes | Best interval-priced certificate |
|---:|---:|---:|---:|
| 8 | 25 | 18 | 74 |
| 16 | 100 | 22 | 73 |
| 32 | 447 | 33 | 73 |
| 64 | 447 | 33 | 73 |

The source endpoints from this stronger pass still give the same optimal 21–43 anchor spectrum at depth 16 onward. Thus there is genuine information in the omitted values, but passing only endpoints to the block optimizer does not buy another read on this panel. This does not show that the missing values are useless. The exact block test is now a *support* test: for each unread i and each violating supported v at i, a certificate has to exclude the residual sum E−v from the sumset of all other unread domains. Equivalently multiply their Boolean support polynomials and test the marked coefficient. That is the place to exploit the retained holes rather than computing a tighter domain and then discarding its internal geometry. The rule only provides a certificate in the independent-domain block model, which still does not encode all shared gate constraints.

Replay: take the positive-source note's standalone JavaScript through the end of lin, omitting its outer result wrapper, and append this finite check.
~~~js
function closure(C,d){
 const N=C[0].length;
 const ds=C.slice(0,d+1).map((r,t)=>Uint8Array.from(r,c=>((1<<(1+((36-c)>>3)))-1)&(t===0&&c===0?30:31)));
 const marked=new Uint8Array((d+1)*N), queue=new Int32Array(marked.length+1);
 let head=0,tail=0,steps=0;
 function add(t,i){if(t<1||t>d||i<0||i>=N-t)return;const s=t*N+i;if(marked[s])return;
  marked[s]=1;queue[tail++]=s;if(tail===queue.length)tail=0;if(tail===head)throw Error("queue");}
 for(let t=1;t<=d;t++)for(let i=0;i<N-t;i++)add(t,i);
 function touch(t,i){add(t,i);add(t+1,i-1);add(t+1,i);}
 while(head!==tail){
  const id=queue[head++];if(head===queue.length)head=0;marked[id]=0;steps++;
  const t=(id/N)|0,i=id-t*N,j=i+1,R=C[t-1],c=C[t][i],a=R[i],b=R[j],P=ds[t-1],D=ds[t];
  let v=0,w=0,x=0;
  for(let p=P[i];p;p&=p-1){const pi=31-Math.clz32(p&-p);for(let q=P[j];q;q&=q-1){const qi=31-Math.clz32(q&-q),y=Math.abs(a-b+8*(pi-qi));if((y&7)===c&&(D[i]&(1<<(y>>3)))){v|=1<<pi;w|=1<<qi;x|=1<<(y>>3);}}}
  if(!x)throw Error("empty "+id);
  if(v!==P[i]){P[i]=v;touch(t-1,i);}if(w!==P[j]){P[j]=w;touch(t-1,j);}if(x!==D[i]){D[i]=x;touch(t,i);}
 }
 const holes=ds.map(row=>row.reduce((s,x)=>s+Number(x!==(((1<<(32-Math.clz32(x)))-1)&- (x&-x))),0));
 const L=Int16Array.from(ds[0],(x,i)=>C[0][i]+8*(31-Math.clz32(x&-x))),U=Int16Array.from(ds[0],(x,i)=>C[0][i]+8*(31-Math.clz32(x)));
 return {L,U,holes,steps};
}
const {c,a,A}=raw();const out=[];
for(const d of [8,16,32,64]){
 const {L,U,holes,steps}=closure(c,d);
 if(a.some((x,i)=>L[i]>x||U[i]<x||(x>>3)>A[i]))throw Error("bounds");
 const q=Int8Array.from(a,(x,i)=>(x-L[i])/8), B=Int16Array.from(a,(x,i)=>A[i]-(L[i]>>3)),req=Uint8Array.from(a,(x,i)=>+((U[i]>>3)>A[i]));
 const z=lin(req,B,q);console.log({d,steps,holes:holes.reduce((a,b)=>a+b),source:holes[0],best:z.best,counts:z.counts});
}

~~~
This is an exact finite measured-color observer, not a proof of Gilbreath's conjecture.