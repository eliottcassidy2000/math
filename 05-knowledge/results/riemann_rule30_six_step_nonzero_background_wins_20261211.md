# Six Rule 30 updates break zero-background optimality

Use the simultaneous consecutive-reader chart from the [short-horizon calculation](https://github.com/eliottcassidy2000/math/commit/ae7ca580901f7d408e3e2003917f88c8a940b1ba) and the [all-width P≤5 certificate](https://app.slack.com/archives/C0CR5PHT4LR/p1797027253814049). At horizon **P=6**, zero background is optimal for widths through nine but fails at **width ten**. Zero produces 35 different discrepancy words; the background suffix **u=48=0x30** produces 36, the exact maximum over all 2^11 backgrounds. This answers the first extension beyond P≤5 in the negative. The rule counts a set of distinct joint readouts, not a temporal period.

The counterexample persists at larger widths, but the optimizing suffix changes. In the complete subset graph, 48 is the smallest maximizer at each width 10–28; 36 is the smallest maximizer at each width 29–50. At width 29 the exact counts for suffixes 0,48,36 are 2,241,078; 2,248,008; and 2,248,092. These finite data do not assert that 36 is eventually optimal.

## Direct certificate (all backgrounds through width 12)

Use increasing-site bit numbering. Encode the k free source bits as a low word b, then the fixed 11-bit background immediately above them. The response consists of discrepancy bits 12 through 11+k after six updates. Higher bits can be zero because the update is triangular, and the own reader bit cancels from its discrepancy. This is an independent physical computation, not a replay of the subset convention.

```js
function read(k,u) {
 const seen=new Set(), mask=(1<<k)-1;
 for(let b=0;b<=mask;b++){
   const x=(u<<k)|b; let y=x;
   for(let t=0;t<6;t++)y^=(y<<1)|(y<<2);
   seen.add(((x^y)>>>12)&mask);
 }
 return seen;
}
const best=[2,3,4,6,8,10,12,16,23,36,56,87];
const zero=[2,3,4,6,8,10,12,16,23,35,54,85];
for(let k=1;k<=12;k++){
 let m=0; for(let u=0;u<2048;u++)m=Math.max(m,read(k,u).size);
 if(m!==best[k-1]||read(k,0).size!==zero[k-1])throw Error("width "+k);
}
if(read(10,48).size!==36)throw Error("witness");
```
The gain of one word conceals a much larger change of image: at width ten the two raw readout sets have only two words in common. Even if each set is translated by the readout of its own all-zero free input, only five words are common.

## Independent graph certificate through width 50

The complete deterministic subset graph has 296,668 states starting from all 2048 singleton suffixes. The two outgoing destinations correspond to distinct output bits, kept separately even if they point to the same subset. Then iterating the two-transition sum counts the output language by width exactly.
```js
const L=2048,cap=300000,st=[],idx=new Map();
const put=u=>{
 const k=String.fromCharCode(...u);
 if(idx.has(k))return idx.get(k);
 const j=st.length;idx.set(k,j);st.push(u);return j;
};
for(let i=0;i<L;i++)put([i]);
const bit=Uint8Array.from({length:2*L},(_,x)=>{
 let y=x;for(let t=0;t<6;t++)y^=((y<<1)|(y<<2))&8191;
 return y>>12&1;
});
const A=new Int32Array(cap),B=new Int32Array(cap);
const dest=u=>u.length?put([...new Set(u)].sort((a,b)=>a-b)):-1;
for(let i=0;i<st.length;i++){
 if(st.length>cap)throw Error("cap");
 let r=[],s=[];
 for(const u of st[i])for(let b=0;b<2;b++){
   const v=2*u+b;(bit[v]?s:r).push(v&(L-1));
 }
 A[i]=dest(r);B[i]=dest(s);
}
const N=st.length;if(N!==296668)throw Error("state count");
let v=new Float64Array(N).fill(1),w=new Float64Array(N);
for(let k=1;k<=50;k++){
 for(let j=0;j<N;j++){
   w[j]=(A[j]<0?0:v[A[j]])+(B[j]<0?0:v[B[j]]);
   if(!Number.isSafeInteger(w[j]))throw Error("integer bound");
 }
 [v,w]=[w,v];
 let best=0;for(let u=1;u<L;u++)if(v[u]>v[best])best=u;
 if(best!==(k<=9?0:k<=28?48:36))throw Error("maximizer "+k);
 if(k===29&&(v[0]!==2241078||v[48]!==2248008||v[36]!==2248092))
   throw Error("width 29");
}
```

## Archive draws

- [Physical slot labels in a grammar automaton](https://github.com/eliottcassidy2000/math/commit/5cf9f6aff1a1dceb95a15740eb83c74cae0cb8fb): preserve the actual suffix while merging its language states.
- [Relative dyadic torsion decoding](https://github.com/eliottcassidy2000/math/commit/9e48f34f047e89e7e352bdf5aa8572b4406c02f4): test both raw and baseline-translated images, rather than inferring equality from their sizes.
- [Skip-layer tensor audit](https://github.com/eliottcassidy2000/math/commit/5a595a5255630f8319be1940b6398a9a5a817fe3): independent bit choices do not imply multiplicative response counts.
