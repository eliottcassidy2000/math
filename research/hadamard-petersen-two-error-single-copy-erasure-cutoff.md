# Two wrong replies: when a second physical copy becomes indispensable

[Lagrange's single-copy cutoff for one lie](https://github.com/eliottcassidy2000/math/blob/544bfd21dadee223027752fdd08346074cebd0d9/research/lagrange-petersen-feedback-single-copy-four-erasure-threshold.md) has a discontinuous two-lie analogue. The same six-name physical pair model is used, with a known atlas. An erased read spends its physical copy.

| Cap per logical pair | Name, up to two wrong replies and s erasures | Name and unknown calibration |
|---|---|---|
| 1 | 9+s for s=0..3; impossible from s=4 | 10+s for s=0..2; impossible from s=3 |
| 2 | 9+s for s=0..5 | 10+s for s=0..5 |

The last row asserts nothing after s=5. In the first row there is no intermediate range where one physical copy merely costs extra attempts.

**Lower bounds.** The [no-erasure floors 9 and 10](https://github.com/eliottcassidy2000/math/blob/cbb7aeee271661a35932712901fb813ac8dbf1a8/research/hadamard-petersen-slab-two-error-read-budgets.md) still apply after the adversary erases the first s attempts, costing s additional attempts. With one copy the full 15-site word has ordinary pair distance eight and signed minimum distance seven. If d<=4+s there is a shared record for two candidates: erase up to s differing positions then split the others into sets of size at most two. This preassigned common record works even against a decision tree. It proves the two impossibility thresholds.

**Upper bounds.** The replay below searches and checks four trees, at maximal claimed erasure counts per column and cap. For smaller s, skip the initial question, discard its copy for free and use its erased subtree; iterate as needed. This saves one physical attempt without giving new information. Each state records three disjoint candidate masks, remaining attempts, remaining erasures, and copy usage. A pruning test after an announced erasure or reported bit counts the remaining error-ball volume: the adversary could prescribe the remaining erasures first, so only r−s binary sites are available. Another counts *remaining* pairwise disagreements, weighting each possible physical copy individually. It discards no valid tree by the same common-record argument. Explicit DFS replay separately tests every allowed path for every state of the hidden name and calibration.

```js
const pc=Array.from({length:4096},(_,i)=>i.toString(2).replace(/0/g,"").length),E=[];
for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)E.push(1<<i|1<<j);
for(const [signed,s0,cap] of [[0,3,1],[1,2,1],[0,5,2],[1,5,2]]){
  const n=signed?12:6,q=9+signed+s0,all=(1<<n)-1,M=E.map(x=>signed?x|((63^x)<<6):x);
  const ids=Array.from({length:n},(_,i)=>1<<i),bad=new Set();
  const D=ids.map((_,i)=>ids.map((_,j)=>M.flatMap((m,k)=>((m>>i)^(m>>j))&1?[k]:[])));
  const wt=(a,b,c,k)=>pc[a]*(1+k+k*(k-1)/2)+pc[b]*(1+k)+pc[c];
  function go(a,b,c,r,s,p){
    const u=a|b|c;if(pc[u]<=1)return u;
    const z=r-s;if(z<=0||wt(a,b,c,z)>2**z)return null;
    const key=[a,b,c,r,s,p].join(",");if(bad.has(key))return null;
    const l=ids.map(x=>a&x?2:b&x?1:c&x?0:-1),rem=E.map((_,i)=>cap-(p>>(2*i)&3));
    for(let i=0;i<n;i++)if(l[i]>=0)for(let j=i+1;j<n;j++)if(l[j]>=0&&D[i][j].reduce((v,k)=>v+rem[k],0)<=l[i]+l[j]+s){bad.add(key);return null;}
    const opts=[];
    for(let i=0;i<15;i++)if(rem[i]){
      const m=M[i],x=all^m,L=[a&x,(b&x)|(a&m),(c&x)|(b&m)],R=[a&m,(b&m)|(a&x),(c&m)|(b&x)];
      const w=wt(...L,z-1),v=wt(...R,z-1);
      if(Math.max(w,v)<=2**(z-1))opts.push([Math.max(w,v),i,L,R,w>=v]);
    }
    opts.sort((a,b)=>a[0]-b[0]);
    for(const [_,i,L,R,first] of opts){
      const p1=p+(1<<(2*i)),X=s?go(a,b,c,r-1,s-1,p1):0;if(X===null)continue;
      const A=go(...(first?L:R),r-1,s,p1);if(A===null)continue;
      const B=go(...(first?R:L),r-1,s,p1);if(B!==null)return first?[i,A,B,X]:[i,B,A,X];
    }
    bad.add(key);return null;
  }
  const T=go(all,0,0,q,s0,0);if(!T)throw Error("missing tree");
  const used=Array(15).fill(0);let leaves=0;
  function verify(t,h,l,e,d){
    if(!Array.isArray(t)){if(t!==1<<h||d>q)throw Error("leaf");leaves++;return;}
    const [i,Z,O,X]=t;if(++used[i]>cap)throw Error("physical copy");
    const y=M[i]>>h&1;
    verify(y?O:Z,h,l,e,d+1);
    if(l)verify(y?Z:O,h,l-1,e,d+1);
    if(e)verify(X,h,l,e-1,d+1);
    used[i]--;
  }
  for(let h=0;h<n;h++)verify(T,h,2,s0,0);
  console.log(signed,cap,s0,q,leaves);
}
```