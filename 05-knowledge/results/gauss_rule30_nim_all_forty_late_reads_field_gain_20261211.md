# Two field-gain banks give all forty late Rule 30 phases pairwise independence

**Proved at cyclic width 8, no refresh.** Euclid's late-pair obstruction and [Shannon's independent 76-edge incompatibility graph](rule30_nim_late_phase_incompatibility_matching_20261211.md) hold for spatial rotations. A different permitted operation, multiplying the output at a chosen time by a nonzero Nim-field scalar before adding its row contribution, removes every pair obstruction. [Riemann's bit-swap repair](riemann_rule30_nim_late_rotation_obstruction_one_swap_repair_20261211.md) treats a specific pair by a different operation.

- For any nominated pair of late time phases, one full unmodified weight bank and one full bank with a relative output gain of **65** suffice. In fact 56 distinct nonidentity gains have this universal guarantee.
- Two full banks can also make **all 40 phases pairwise independent on the same input rows**, with a single time-dependent gain schedule for the second bank. This is 510 independent rows, not 510 refreshed rows per time. No claim of 40-way joint independence.
- Within the original rotation-only setting, exactly 38 of the 390 oriented time-histogram/gap classes are unrepairable. Over the remaining classes (also admitting the separate same-phase read), the only minimum sets of full relative-phase banks that repair every class are 7 phases, either omit phase 7 or omit phase 1.

## Residue and scalar reduction

For \(t\ge16\), the state lies on the eventual Rule 30 cycles (joint period 40). Its histogram has exact period 10, checked by advancing the full 256-state histogram. Thus a late-pair Walsh table \(W_{i,d}(a,b)\) depends only on \(i=(t-16)\bmod10\) and \(d=(u-t)\bmod40\). The full 255 nonzero field weights act freely and transitively on nonzero dual masks. Relative rotation by \(r\) contributes the single-row factor \(W_{i,d}(L_w a,\rho^{-r}L_w b)\), where \(L_w\) is the transpose of field multiplication. Normalize \(b=1\). The exact replay finds no marginal obstruction; both individual bytes are made uniform at every late time by the ordinary full bank. The 38 unrepairable distinct-time classes have normalized surviving old masks \(\{1\}\) in 30 cases, \(\{2,3\}\) in four, and \(\{1,2,3\}\) in four. This independently recovers 76 unordered edges on the actual 40 phases.

For the field-gain calculation, let \(B_{i,d}\) denote the surviving normalized old masks for **unrotated** full weights, and index each nonzero old mask by its exponent \(e\) in the dual orbit \(L_{18^e}1\). A bank whose second read has relative field gain \(18^z\) reindexes the same unrotated list by \(e\mapsto e-z\). In two full banks one of which is unmodified, a mode can survive only if \(z\) belongs to the set of differences of two exponents in \(B_{i,d}\). Taking the union of those finite difference sets leaves 56 nonzero \(z\)'s, including \(z=5\), which gives the gain \(18^5=65\). One fixed full gain bank cannot do this: by itself each gain just applies an invertible scalar to the summed byte and cannot change independence.

## One bank schedule for simultaneous pairwise independence

Use 255 distinct weights in each of two independent groups of rows. At time \(16+i\), read group one as usual. Multiply the *group-two* contribution by \(18^{c_i}\) before combining the two groups. Keep the schedule periodic. The exact certificate checks all 780 pairs against the corresponding forbidden exponent difference sets, with

```text
3,11,1,8,1,2,6,8,13,1,4,1,6,14,15,0,4,14,5,0,15,0,9,2,9,10,13,6,7,10,7,10,11,12,11,14,5,12,3,11
```

Every pair has no surviving nonconstant character. More than two-time interactions would require a different certificate; no implication of mutual independence is used.

## Exact replay

Integer Walsh transforms on the late state histograms, normalized scalar orbits, and a 40-label certificate. No stochastic estimates.

```js
const N=256,p=new Uint8Array(N);for(let i=1;i<N;i++)p[i]=p[i>>1]^(i&1);
function m(a,b,n=8){if(n===1)return a&b;const h=n>>1,L=(1<<h)-1,A=a&L,B=a>>h,C=b&L,D=b>>h,bd=m(B,D,h);return (m(A,C,h)^m(1<<(h-1),bd,h))|((m(A,D,h)^m(B,C,h)^bd)<<h)}
const T=Array.from({length:N},(_,w)=>Uint8Array.from({length:N},(_,a)=>{let z=0;for(let i=0;i<8;i++)z|=p[m(w,1<<i)&a]<<i;return z;}));

const rr=(x,r)=>((x>>r)|(x<<(8-r)))&255, R=x=>rr(x,7)^(x|rr(x,1));
const H=[];let f=Array.from({length:N},(_,i)=>i);
for(let h=0;h<56;h++){if(h>=16){const A=new Uint8Array(N);for(const x of f)A[x]++;H.push(A);}f=f.map(R);}
for(let i=10;i<40;i++)if(H[i].some((x,j)=>x!==H[i-10][j]))throw Error("histogram period");
const M=[Array.from({length:N},(_,i)=>i)];for(let i=1;i<40;i++)M.push(M.at(-1).map(R));
const result=[],phaseSets=new Set(),minHist=[];
for(let i=0;i<10;i++){
 const A=H[i], supp=Array.from({length:N},(_,i)=>i).filter(j=>A[j]);
 const out=[];
 for(let d=0;d<40;d++){
  const W=Array.from({length:N},(_,b)=>{const a=new Int16Array(N);for(const x of supp)a[x]=p[M[d][x]&b]?-A[x]:A[x];for(let bit=1;bit<N;bit<<=1)for(let j=0;j<N;j+=2*bit)for(let l=j;l<j+bit;l++){const u=a[l],v=a[l+bit];a[l]=u+v;a[l+bit]=u-v;}return a;});
  let bad=[],raw=[],sets=[];
  for(let a=0;a<N;a++){
   let hit=0;
   for(let w=1;w<N;w++){
    const L=T[w], b=L[1], u=L[a];
    for(let r=0;r<8;r++)if(!(hit&(1<<r))&&W[rr(b,r)][u]===0)hit|=1<<r;
    if(hit===255)break;
   }
   if(!hit)bad.push(a);if(!(hit&1))raw.push(a);sets.push(hit);
  }
  if(!bad.length)for(const q of sets)phaseSets.add(q);out.push({bad,raw});
 }
 result.push(out);
}

const E=[1];for(let i=1;i<255;i++)E.push(m(E[i-1],18));
const ln=Array(256);for(let i=0;i<255;i++)ln[T[E[i]][1]]=i;
const badPairs=result.flatMap(p=>p.flatMap((x,d)=>d&&x.bad.length?[x.bad]:[]));
const shapes=badPairs.reduce((t,z)=>(t[z]=(t[z]||0)+1,t),{});
const forbidden=new Set();
for(const q of result.flat().map(x=>x.raw))for(const a of q)for(const b of q)if(a!==b){
 if(ln[a]===undefined||ln[b]===undefined)throw Error("biased marginal");
 forbidden.add((ln[b]-ln[a]+255)%255);
}
for(const x of result.flat())if(x.raw.includes(0))throw Error("biased output");
const good=E.filter((_,i)=>i>0&&!forbidden.has(i));
const phaseOK=Array.from({length:255},(_,i)=>i+1).filter(m=>Array.from(phaseSets).every(q=>q&m));
const pc=m=>m?1+pc(m&(m-1)):0, low=Math.min(...phaseOK.map(pc));
const small=phaseOK.filter(m=>pc(m)===low);
const check={bad:badPairs.length,shapes,good:good.length,has65:good.includes(65),low,small,phaseSetCount:phaseSets.size};
console.log(check);

const tags=[3,11,1,8,1,2,6,8,13,1,4,1,6,14,15,0,4,14,5,0,15,0,9,2,9,10,13,6,7,10,7,10,11,12,11,14,5,12,3,11];
for(let i=0;i<40;i++)for(let j=i+1;j<40;j++){
 const B=result[i%10][j-i].raw.map(a=>ln[a]), z=(tags[j]-tags[i]+255)%255;
 if(B.some(a=>B.includes((a+z)%255)))throw Error("tag schedule");
}
if(check.bad!==38||check.good!==56||!check.has65||check.low!==7||String(check.small)!=="127,253")throw Error("frontier");

```
