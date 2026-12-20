# Extend the sharp row-161 erasure range using signed residue anchors

Same final-prefix fixture of 2,097,152 half-gaps, same inherited ten tests, ordinary bands and parities, and the same four signed marks as [Neményi's eighth-erasure threshold](https://github.com/eliottcassidy2000/math/blob/f23e32412f63f9987e81dd5bf346b258c9496a2a/research/nemenyi-gilbreath-row161-distinct-erasure-eighth-threshold.md). No endpoint or raw magnitude reads, no additional divisibility tests, distinct intervals.

**Result.** The sharp number is e+4 for every e from 8 through **1,914,439**, extending the range 667,396 erasures beyond the forward singleton-anchor proof. Even if anchor eligibility must use only forward reachability rather than the whole fixed-prefix band tape, the same idea reaches **1,667,064**. These are proved ranges, not the maximum possible erasure count for four surviving reports.

A matching interval compares the displacements of its endpoint positions modulo 3 (taking positions in ordinary prime units, not half-gap units; multiplying by 2 permutes the nonzero residues). A selected mark can shift from its actual position by either zero or a specified residue s≠0. An anchor need not be fixed: it suffices that s is absent from the anchor's possible residues. This leaves the positive and negative marks with different pools. Try qualifying anchor comparisons at the current mark until one survives; reject a mismatch, and on an agreement know that this mark has its observed position. In fact the signed marks have just the two exact positions checked below. Ignore the four marks as potential anchors, so that none of the intervals used at one mark can be reused at a different mark. Once four agreements survive, the [same four-cut certificate](https://github.com/eliottcassidy2000/math/blob/ed8c50d4ba527e20570aa857e9fcb5ec776bf41f/research/shannon-gilbreath-two-million-optimal-two-interval-bit-certificate.md) applies. With a pool of size e+1 at each mark this costs e+4. Neményi's lower bound applies unmodified, even to exact-sum reports.

| Allowed residue shifts at an anchor | Forward band tape only | Whole prefix, future-pruned |
|---|---:|---:|
| {0} | 1,285,083 | 1,731,962 |
| {0,+1} | 430,084 | 182,709 |
| {0,−1} | 381,982 | 182,478 |
| Both nonzero shifts possible | 0 | 0 |
| Smallest pool | 1,667,065 | 1,914,440 |

The backward pass keeps **all** terminal states, not a supplied or inferred single endpoint. Here the inherited wheel happens to leave a single terminal state, but the computation does not initialize at the observed terminal prime. Compare with 1,247,044 forward exact singleton cuts and 1,730,533 future-pruned exact singleton cuts. The remaining gain comes from what each comparison needs to see: it need only exclude a *specific* displacement of a marked endpoint.

## Replay

Use the `fixture(N)` function from the [pinned open-path replay](https://github.com/eliottcassidy2000/math/blob/a7dbf8f567c118b9b16f8c6bcfb00e721f47ee5f/research/shannon-gilbreath-online-wheel-stream-open-path-register-million-prefix.md). Here the read bank is as usual centered on the actual row, so actual reference positions are used to label interval tests, not to filter compatible paths. The state k at each cut counts how many allowed gaps have selected their upper band value so far. Advancing keeps k or increases it by one; the actual prime position of a state is bases[i]+4k.
```js
const N=2097152,Q=[3,5,13,43,47,67,193,761,1223,1409],{P,lo,hi}=fixture(N);
const M=new Uint8Array(4+2*hi.reduce((a,b)=>a+b,0)).fill(1);
for(const p of Q)for(let k=2*p;k<M.length;k+=p)M[k]=0;
const bases=new Int32Array(N+1),off=new Int32Array(N+2),buf=new Int32Array(2*N);
let u=1;off[1]=1;bases[0]=3;
function push(k){if(u>=buf.length)throw Error("storage");buf[u++]=k;}
for(let i=0;i<N;i++){
 const base=bases[i]+2*lo[i];bases[i+1]=base;const b=hi[i]!==lo[i];let last=-1;
 for(let j=off[i];j<off[i+1];j++){
  const k=buf[j];
  if(k!==last&&M[base+4*k])push(last=k);
  if(b&&M[base+4*(k+1)])push(last=k+1);
 }
 off[i+2]=u;
}
const marks=[1094424,1319933,1319943,1319945], Fcnt=Array(8).fill(0), Bcnt=Array(8).fill(0);
let L=new Set(buf.slice(off[N],off[N+1])),fs=0,bs=0;
function sig(i,X){let m=0;for(const k of X)m|=1<<(((bases[i]+4*k-P[i+1])%3+3)%3);return m;}
for(let i=N;i>=0;i--){
 const F=buf.subarray(off[i],off[i+1]),j=marks.indexOf(i);
 if(F.length===1)fs++;if(L.size===1)bs++;
 if(j<0){Fcnt[sig(i,F)]++;Bcnt[sig(i,L)]++;}
 else{
  const actual=P[i+1],expected=j<2?-4:4, delta=[...L].map(k=>bases[i]+4*k-actual);
  if(delta.length!==2||!delta.includes(0)||!delta.includes(expected)||sig(i,F)!==(j<2?5:3))throw Error(i);
 }
 if(i){
  const S=new Set(),b=hi[i-1]!==lo[i-1];
  for(let j=off[i-1];j<off[i];j++){const k=buf[j];if(L.has(k)||(b&&L.has(k+1)))S.add(k);}
  L=S;
 }
}
if(u!==3029230||fs!==1247044||bs!==1730533||
   Fcnt.join()!=="0,1285083,0,430084,0,381982,0,0"||
   Bcnt.join()!=="0,1731962,0,182709,0,182478,0,0") throw Error("census");
```

This is finite observation complexity. It does not constrain how absolute differences propagate beyond the known prime prefix.
