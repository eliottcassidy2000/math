# Rule 30 editing: short periodic phases can be stitched at sublinear cost in descriptions

Let the original left half of a Rule 30 seed be fair IID. Give an editor the entire right half and the center for free, allow them to inspect the tape, and measure the density of negative sites they change. Almost surely the following holds simultaneously for every resulting center trace whose length-n prefix can be split into o(n) intervals, each following a periodic binary pattern of period at most five: **at least 28.7% (287/1000) of the left sites must change in lower asymptotic density.** The cuts, phases, periods and right tape may all be chosen adaptively. No matching construction or result about the fixed single-1 seed is claimed.

This extends the [alternating-center bound](https://github.com/eliottcassidy2000/math/commit/284fdb891819961b9c1073563bb5fa4f3c903d56) in a different direction from the larger alternating-only bound. It covers an uncountable family; choosing arbitrarily long alternating constant-zero and constant-one phases is already not a countable union of eventually periodic targets.

## Directed graph for one phase

Use the [backward column recovery](https://github.com/eliottcassidy2000/math/commit/4a0344ebc9459c42ca7b791173b244bfdd846b78). Given c_t at the center, the forced left-neighbor trace is c_(t+1) XOR (c_t OR r_t), where r_t is the current first right bit. Thus only r_t with c_t=0 is recorded. The complete center word through time n and these marks determine one initial negative n-bit prefix: after recovering the column −1 trace, invert successively to columns −2,−3,… on the shrinking left triangle. Thus there cannot be more candidate left prefixes than marked descriptions. Arbitrary boundary inputs may expand this description set but cannot make the upper bound unsound.

For one known repeated word p, a right-strip automaton stores its current phase and the subset of h-bit right profiles compatible with earlier marks. At each tick each profile may take either external bit at site h+1. When c=0 branch by r_t, filter profiles accordingly and propagate; when c=1 use one unlabeled continuation from all profiles. The two marks cannot be merged even if they have the same successor: edges count output descriptions, not hidden paths. This is a deterministic automaton on descriptions. The full-period operator A^p is used in the certificate rather than one-tick row ratios: a masked tick and two distinguishable ticks should not be required to have the same transient row growth. Put v=A^(80p)1. The exact entrywise certificate is

```
D^p A^p v ≤ B^p v,      D = 1,000,000.
```

With v≥1, the number of possible marked words of length N has bound C(B/D)^N, where C depends on the pattern and the bounded remainder modulo its period. Unlisted rotations are covered: starting at any phase, set aside at most p−1 initial ticks (at most 2^(p−1) patterns on the right) then restart with the whole state bank at the representative's phase. This may overcount, which is harmless. For constant zero the observed first right bit is monotone under OR, giving at most N+1 descriptions; for constant one, none is read. Both are bounded by C times the largest nonconstant rate raised to N.

## Exact certificates

Width 17, all twelve nonconstant primitive rotation classes through period five (123,072 nonempty reachable states total):

| Motif | States | B (per tick, denominator one million) |
|---|---:|---:|
| 01 | 7626 | 1074457 |
| 001 | 5765 | 1065592 |
| 011 | 8487 | 1084321 |
| 0001 | 11735 | 1081216 |
| 0011 | 7107 | 1070022 |
| 0111 | 5208 | 1063448 |
| 00001 | 13077 | 1098094 |
| 00011 | 13774 | 1078977 |
| 00101 | 14583 | 1088672 |
| 00111 | 11251 | 1078568 |
| 01011 | 12962 | 1085071 |
| 01111 | 11497 | 1095726 |

The largest B is 1,098,094, attained in this certificate at 00001. Different bounds for equal-switch-rate words are bounds on the relaxed languages, not a proof that the physical capacities differ. Separately, retaining 22 right sites for the alternating case gives 28,080 two-tick states and exact upper rate 1.103651 per **two** ticks, using v=A^240 1 on that two-tick graph. It yields **34.42%** left edit cost for every eventually alternating center. This extends [Lagrange's width 18](https://github.com/eliottcassidy2000/math/commit/284fdb891819961b9c1073563bb5fa4f3c903d56) and [Parmenides's independently improved width 20](https://app.slack.com/archives/C0CR5PHT4LR/p1796963611116759). The general strip pressure convergence [proved by Cauchy](https://github.com/eliottcassidy2000/math/commit/ad97a501c442c40a3dd9e100df26812559e7f393) concerns the all-trace language; here the constraint is on the description via sparsely changing periodic regimes, not low switch density of the actual center bits.

## Glue regimes without prespecifying any targets

Choose a common rate b≥max(B/D)>1 and a common constant C for every motif and phase. A cutting of n ticks into j parts gives at most C^j b^n right-mark patterns for each choice of motifs, by restarting the strip bank at each cut. There are at most M^j choices of motifs and phases for a fixed finite M and at most binomial(n−1,j−1) sets of cut positions. The final center bit can be reserved separately with a factor two. Thus, for j≤δn, the union of all reconstructed left prefixes has exponent at most

```
log2 b + H2(δ) + δ log2(CM) + o(1).
```

For rational a/d=28.7% (287/1000), the integer inequality checked below is exactly H2(a/d)+log2 b<1. Choose δ>0 small enough to retain the strict gap. A Hamming ball of radius (a/d)n has at most 2^(H2(a/d)n) binary words, so the probability that any candidate prefix is within that distance is summable. Borel–Cantelli gives one probability-one event for **every** target admitting a sublinear number of pieces. Neither the placement of the cuts nor the number of possible target traces needs to be countable. The same proof works at every α<H2^(-1)(1−log2 b). For a single prescribed motif use its own sharper B/D.

## Three archival mechanisms

* [Round-tournament necklaces (S523)](https://github.com/eliottcassidy2000/math/commit/2e0e82bdb9fc5eb2d3747bd87e36b2586c0e6744) organizes clock configurations by cyclic rotations. Here each primitive rotation class is counted once, while reversal and complementation are deliberately not assumed.
* [Safe Mahler codes (THM-4654)](https://github.com/eliottcassidy2000/math/commit/49de77788cf3c8152627b53df41b59a14a3097cc) compresses a family of suffix constraints into a single evolving slack and proves exact block effects. The analogous compression here is the determinized set of hidden profiles; counting its paths only after determinization is essential.
* [Hamming neighborhoods in S339](https://github.com/eliottcassidy2000/math/commit/ad9da35518212929a802ccf09144ea8f90ef8b91) separates metric-ball growth in the labeled cube from fibers of a quotient. Here the edit radius is measured in the physical left tape, not in the quotient of histories that share a marked center trace.

## Integer replay

```javascript
function graph(p,h){
 const n=1<<h,M=n-1,up=(z,a,b)=>((z<<1|a)^(z|((z>>1)|(b<<(h-1)))))&M;
 const map=p.map(()=>new Map()),V=[null],P=[0],E=[],mark=new Uint32Array(n);let stamp=0;
 function add(j,S){if(!S.length)return -1;S.sort((a,b)=>a-b);const key=S.join(),Q=map[j];
  const old=Q.get(key);if(old!==undefined)return old;const i=V.length;Q.set(key,i);V.push(S);P.push(j);return i;}
 for(let i=0;i<V.length;i++) {
  const t=P[i],a=p[t],next=(t+1)%p.length,S=V[i],out=[];
  for(let c=0;c<2-a;c++){
   const Z=[],s=++stamp;
   const emit=z=>{for(let b=0;b<2;b++){const y=up(z,a,b);if(mark[y]!==s){mark[y]=s;Z.push(y);}}};
   if(!i)for(let z=a?0:c;z<n;z+=a?1:2)emit(z);
   else for(const z of S)if(a||(z&1)===c)emit(z);
   out.push(add(next,Z));
  }
  E.push(out);V[i]=null;
 }
 return E;
}
function report(E,p,K=80) {
 const apply=v=>E.map(row=>row.reduce((s,j)=>j<0?s:s+v[j],0n));
 let v=E.map(()=>1n);for(let j=0;j<K*p;j++)v=apply(v);
 let w=v;for(let j=0;j<p;j++)w=apply(w);
 const D=1000000n;let best=0n,dp=D**BigInt(p);
 for(let i=0;i<v.length;i++){let lo=best,hi=2n*D;while(lo<hi){const m=(lo+hi)>>1n;if(m**BigInt(p)*v[i]>=dp*w[i])hi=m;else lo=m+1n;}best=lo;}
 return best;
}
function dfaFast(h,cap=120000){
  const n=1<<h, M=n-1, up=(z,a,b)=>((z<<1|a)^(z|((z>>1)|(b<<(h-1)))))&M;
  const mark=new Uint32Array(n),seen=new Map(),V=[],E=[]; let stamp=0;
  function add(s){if(!s.length)return -1;s.sort((a,b)=>a-b);const key=s.join();let i=seen.get(key);if(i!==undefined)return i;i=V.length;seen.set(key,i);V.push(s);return i;}
  V.push(null); // initial full subset; its two successors are handled below
  for(let i=0;i<V.length;i++) {
    if(V.length>cap)throw Error("cap "+V.length);
    const S=V[i], s=[[],[]], t0=++stamp, t1=++stamp;
    for(let b=0;b<2;b++) {
      const t=b?t1:t0;
      function addz(z){
        let u=up(z,0,0),v=up(z,0,1);
        for(let f=0;f<2;f++){
          let x=up(u,1,f),y=up(v,1,f);
          if(mark[x]!==t){mark[x]=t;s[b].push(x);}if(mark[y]!==t){mark[y]=t;s[b].push(y);}
        }
      }
      if(S===null)for(let z=b;z<n;z+=2)addz(z);
      else for(const z of S)if((z&1)===b)addz(z);
    }
    E.push(s.map(add));
    V[i]=null;
  }
  return E;
}
function certify(E,n=240){
  const apply=v=>E.map(row=>(row[0]<0?0n:v[row[0]])+(row[1]<0?0n:v[row[1]]));let v=E.map(()=>1n);
  for(let k=0;k<n;k++)v=apply(v);
  const w=apply(v);let d=1000000n, max=0n,min=2n*d;
  for(let i=0;i<v.length;i++){const p=d*w[i];const a=(p+v[i]-1n)/v[i],b=p/v[i];if(a>max)max=a;if(b<min)min=b;}
  return [String(max),String(min)];
}
const rows=[["01",7626,1074457],["001",5765,1065592],["011",8487,1084321],["0001",11735,1081216],["0011",7107,1070022],["0111",5208,1063448],["00001",13077,1098094],["00011",13774,1078977],["00101",14583,1088672],["00111",11251,1078568],["01011",12962,1085071],["01111",11497,1095726]];
const representatives=[];
for(let p=2;p<=5;p++) for(let n=0;n<(1<<p);n++){
 const s=n.toString(2).padStart(p,"0"),r=Array.from({length:p-1},(_,j)=>s.slice(j+1)+s.slice(0,j+1));
 if(r.every(a=>a>s)) representatives.push(s);
}
if(String(representatives)!==String(rows.map(a=>a[0]))) throw Error("necklace inventory");
for(const [p,states,B] of rows){
 const E=graph([...p].map(Number),17);
 if(E.length!==states||report(E,p.length)!==BigInt(B))throw Error("phase "+p);
}
const wide=dfaFast(22);
if(wide.length!==28080||certify(wide)[0]!=="1103651")throw Error("alternating");
function checkEntropy(a,d,B,D,p=1n) {
 if(!((B*d**p)**d < (D*2n**p)**d*(a**a*(d-a)**(d-a))**p))
   throw Error("entropy witness");
}
checkEntropy(287n,1000n,1098094n,1000000n);
checkEntropy(3442n,10000n,1103651n,1000000n,2n);

```
