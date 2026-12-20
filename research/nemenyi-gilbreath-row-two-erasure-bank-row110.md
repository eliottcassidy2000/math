# Row 110 from coarser raw data: 27,056 gap magnitudes erased at row two

On the first 262,144 half-gaps between odd primes, ending at 3,681,151, **27,056** individual raw half-gap magnitudes can be replaced by independent finite palettes. Every completion has the **identical entire row two**, not merely a matching numerical bound at row 110. It therefore gives exactly the same odd binary lane at 110, the even-lane cap 2, and leading-one checks. The cap-only two-bit envelope gives a wholly binary row at 128, with no extra exact integer-lane heights read at 110.

For comparison, [the paired sum construction](https://github.com/eliottcassidy2000/math/blob/56fb18fde0a701dc6d085b785e6b362d55e904e6/research/lagrange-gilbreath-row110-paired-sum-erasure-certificate.md) keeps a sum mark on each chosen pair and directly checks row-110 cones. Here the local constraint forgets the change **108 rows earlier**. The [backward quotas](https://github.com/eliottcassidy2000/math/blob/8b2d7a1bd8cea9e1744d3b7b4ed0655457a0d5b7/research/heraclitus-gilbreath-backward-wall-quotas-optimal-sparse-reads.md) supply the cap-only tail.

## The three-site constraint and the exact optimal bank for its named offers

Write F(a,b,c)=abs(abs(a-b)-abs(b-c)), the two-row output. For a raw site i, keep all other raw values fixed. An alternate x must leave F at the three outputs starting i−2,i−1,i unchanged. The first test already leaves at most four possibilities including the original: write y=g_(i−1), A=abs(g_(i−2)−y), B=F(g_(i−2),y,g_i). Then abs(y−x) is A+B or A−B if nonnegative, giving x=y±(A±B). Keep only positive integers of the original parity that pass all three tests. The first three raw sites and the last two are left exact so the early wall is fixed and every tested site has a full range of incident triples. This gives 30,405 individually eligible offers.

Now choose simultaneously between keeping each site exact and using its **entire** allowed palette. A proposal is valid precisely when F is constant at its original value on every product of three consecutive choices. To maximize the number of coarsened sites, walk across the raw input with a four-state register storing which of the last two sites were coarsened. When adding the next site, exhaust its three-site product and retain the highest count per state; future triples only use those two selection bits. Backtracking gives an exact optimum for the stated fixed palettes and boundary restrictions. No optimization over narrower sub-palettes or different metadata is claimed. This handles interactions rather than just spacing changes apart. Restricting each offered alternative to a move of at most two already certifies 8,411 raw sites.

The optimum for full fixed palettes selects 27,056 sites: 25,404 with two choices, 1,307 with three, and 345 with four. Largest spread is 62 half-gap units. The verifier checks 354,623 local choices, then uses the least value in each palette as a representative, giving pre-seed maximum 1, even/odd row-110 maxima (2,1), and the binary deadline at 128. Thus at least 2^25404 * 3^1307 * 4^345 independent raw completions pass. The palette design uses the exact prime reference once; subsequent certification from the supplied palettes does not need the hidden selection. These completions need not be consecutive-prime rows, and the result does not prove infinite renewal.

## Replay (JavaScript)

```js
function blindDP(N=262144,F=[]){
 const S=new Uint8Array(4000000),P=[];for(let i=2;P.length<N+2;i++)if(!S[i]){P.push(i);for(let j=i*i;j<S.length;j+=i)S[j]=1;}
 const A=Uint16Array.from({length:N},(_,i)=>(P[i+2]-P[i+1])/2),blocked=new Uint8Array(N),opts=[];
 for(const j of F)for(let i=Math.max(0,j-2);i<=Math.min(N-1,j+2);i++)blocked[i]=1;
 const f=(a,b,c)=>Math.abs(Math.abs(a-b)-Math.abs(b-c));
 for(let i=0;i<N;i++){
   const L=[A[i]];
   if(i>=3&&i<N-2&&!blocked[i]){
   const y=A[i-1],a=Math.abs(A[i-2]-y),k=f(A[i-2],y,A[i]);const candidates=new Set();
   for(const w of [a+k,a-k])if(w>=0)for(const z of [y+w,y-w])if(z>0&&((z^A[i])&1)===0&&z!==A[i])candidates.add(z);
   for(const z of candidates){
     let safe=true;for(let j=i-2;j<=i;j++){
       const a=A[j],b=A[j+1],c=A[j+2];
       if(f(j===i?z:a,j+1===i?z:b,j+2===i?z:c)!==f(a,b,c)){safe=false;break;}
     }
     if(safe)L.push(z);
   }}
   opts.push(L);
 }
 let last=[0,-1e9,-1e9,-1e9],before=new Uint8Array(4*N), out=null;
 for(let i=0;i<N;i++){
   const now=[-1e9,-1e9,-1e9,-1e9],m=opts[i].length;
   const base=i>=2?f(A[i-2],A[i-1],A[i]):0;
   for(let p=0;p<4;p++)if(last[p]>=0)for(let b=0;b<=(m>1);b++){
     const h=((p<<1)|b)&3, score=last[p]+b;
     if(score<=now[h])continue;
     let ok=true;
     if(i>=2){
       const X=p&2?opts[i-2]:[A[i-2]],Y=p&1?opts[i-1]:[A[i-1]],Z=b?opts[i]:[A[i]];
       outer:for(const x of X)for(const y of Y)for(const z of Z)if(f(x,y,z)!==base){ok=false;break outer}
     }
     if(ok){now[h]=score;before[i*4+h]=p;}
   }
   last=now;
 }
 let state=last.indexOf(Math.max(...last));const J=[];
 for(let i=N-1;i>=0;i--){if(state&1)J.push([i,opts[i].slice().sort((a,b)=>a-b)]);state=before[i*4+state];}J.reverse();
 return {eligible:opts.filter(x=>x.length>1).length,selected:J.length,triple:J.filter(x=>x[1].length===3).length,first:J[0],last:J.at(-1),J};
}
function verify(J,N=262144){
 const sieve=new Uint8Array(4000000),P=[];for(let i=2;P.length<N+2;i++)if(!sieve[i]){P.push(i);for(let j=i*i;j<sieve.length;j+=i)sieve[j]=1;}
 const A=Uint16Array.from({length:N},(_,i)=>(P[i+2]-P[i+1])/2),v=A.slice(),pal=new Map(J);
 const f=(a,b,c)=>Math.abs(Math.abs(a-b)-Math.abs(b-c));let H=2166136261,choices=0;
 for(const [i,L] of J){if(i<3||!L.includes(A[i])||L.some(z=>z<1||((z^A[i])&1)))throw Error("palette");v[i]=L[0];H=Math.imul(H^i,16777619);for(const z of L)H=Math.imul(H^z,16777619);}
 for(let i=0;i<N-2;i++){const B=f(A[i],A[i+1],A[i+2]);for(const a of pal.get(i)??[A[i]])for(const b of pal.get(i+1)??[A[i+1]])for(const c of pal.get(i+2)??[A[i+2]]){if(f(a,b,c)!==B)throw Error(i);choices++;}}
 let top=0;for(let t=0;t<110;t++){top=Math.max(top,v[0]);for(let i=0;i<N-t-1;i++)v[i]=Math.abs(v[i+1]-v[i]);}
 const G=[],A0=[];let oe=[0,0];for(let i=0;i<N-110;i++){const x=v[i];oe[i&1]=Math.max(oe[i&1],x);if(i&1)G.push(x);else A0.push(2-(x&1));}
 if(top>1||oe[0]>2||oe[1]>1)throw Error("seed");
 let r=0,g=G,a=A0;
 while(a.some(x=>x>1)){
   if(a[0]>1)throw Error("post-wall");const b=[];
   for(let i=0;i<a.length-1;i++){const c=g[i],x=a[i],y=a[i+1];b.push(Math.max((x^y)&1,x-c-(c^(y&1)),y-c-(c^(x&1))));}
   a=b;g=g.slice(1).map((x,i)=>x^g[i]);if(++r>9)throw Error("deadline");
 }
 return {top,oe,settled:110+2*r,choices,bag:(H>>>0).toString(16),prime:P.at(-1)};
}
const result=blindDP();
const {J,eligible,selected,triple}=result;
const four=J.filter(x=>x[1].length===4).length;
const spread=Math.max(...J.map(x=>x[1].at(-1)-x[1][0]));
if(eligible!==30405||selected!==27056||triple!==1307||four!==345||spread!==62)throw Error("bank");
const v=verify(J);
if(v.prime!==3681151||v.top!==1||v.oe.join()!=="2,1"||v.settled!==128||v.choices!==354623||v.bag!=="a0d62e0f")throw Error(JSON.stringify(v));
console.log({eligible,selected,triple,four,spread,...v});
```

## Composition: 43,951 erased magnitudes, common binary reset at 112

The two-row optimization can add to [Littlewood's 35,832 dying patches](https://github.com/eliottcassidy2000/math/blob/c1ccabae0b08ee97ed22417f5ef8bc08f7fe449a/research/littlewood-gilbreath-row110-coarse-seed-by-disjoint-dying-patches.md), not just compete with them. Hold the late patch bank fixed, forbidding new positions within two sites of any of its raw marks. The same four-state program selects **8,119 additional row-two palettes**, including 335 ternary and 69 quaternary. Total: **43,951** erased exact magnitudes. Every one of the additional changes disappears at row two under **any** late assignment: the width-three windows that include fresh marks do not include any late mark, so their local equalities do not depend on the late values. Early wall indices are protected, and after row two one invokes the original late-patch certificate.

The following replay uses named functions from the two pinned notes. After `encode`, the composed verifier does not read any omitted gap's actual value: the supplied lower representatives and admissible sets are enough. As an independent end-to-end comparison, compare the resulting common row to the separately generated original prime row. On this exact shared seed 112 is binary (128 still follows if only the lane, cap and parities at 110 are retained).

```js
// Load blindDP above and Littlewood's glue, encode and verify from the pinned note.
const a=glue(262144,110);
if(a.choices.length!==35832)throw Error("late list");
const b=blindDP(262144,a.choices), early=new Map(b.J), data=encode(a.raw,a.choices);
for(const [i,L] of b.J)data.low[i]=L[0];
const C=(x,y,z)=>Math.abs(Math.abs(x-y)-Math.abs(y-z));
let checks=0;
for(let i=0;i<data.low.length-2;i++){
 if(!early.has(i)&&!early.has(i+1)&&!early.has(i+2))continue;
 if(data.hi[i]||data.hi[i+1]||data.hi[i+2])throw Error("a mixed triple");
 const w=C(data.low[i],data.low[i+1],data.low[i+2]);
 for(const x of early.get(i)??[data.low[i]])
 for(const y of early.get(i+1)??[data.low[i+1]])
 for(const z of early.get(i+2)??[data.low[i+2]]){
  if(C(x,y,z)!==w)throw Error("early certificate");
  checks++;
 }
}
if(b.selected!==8119||b.triple!==335||b.J.filter(x=>x[1].length===4).length!==69||checks!==50165)throw Error("bank");
let q=verify(data,110);
if(q.some((x,i)=>x!==a.seed[i]))throw Error("seed mismatch");
for(let t=110;t<=112;t++){
 if(q[0]>1)throw Error("root wall");
 if(t<112)q=Uint8Array.from({length:q.length-1},(_,i)=>Math.abs(q[i+1]-q[i]));
}
if(q.some(x=>x>1))throw Error("deadline");
```

## Eight-gap composition: 73,629 erased magnitudes

Compose instead with [the adaptive bank of 6,865 eight-gap patches](https://github.com/eliottcassidy2000/math/blob/8dfdefddf0469dee59c2f18abdbb9113223ab3b1/research/euclid-gilbreath-row110-adaptive-eight-gap-erasure.md). Fix all of its 54,920 coarsened positions as forbidden within distance two of any new early palette. The four-state pass then gives **18,709** more omissions (922 ternary and 230 quaternary), for **73,629** in all. This preserves the exact row 110 and fully binary row **112**. It does not require inferring individual late choices from a pair sum. The early palettes can have uneven steps and are not all from the standard late four-wide dictionary.

The check below replays all late lifetimes on the mixed bank's lower representative, not just on the original prime tape. Use Euclid's published replay through the construction of `out`, and `blindDP` above. No late patch dies later than in the published schedule; the new canonical replay still has maximum lifetime 108. The mixed early local tests use 116,648 palette triples.

```js
const original=R[D].slice();
const late=out.flatMap(([i])=>Array.from({length:K},(_,j)=>i+j));
const lateSet=new Set(late), B=blindDP(N,late), early=new Map(B.J), raw=R[0].slice();
for(const [i,L] of B.J)raw[i]=L[0];
for(const i of late){const x=raw[i],r=x%4;raw[i]=x-(r===0||r===3?2:0);}
const F=(a,b,c)=>Math.abs(Math.abs(a-b)-Math.abs(b-c));
let local=0;
for(let i=0;i<N-2;i++)if(early.has(i)||early.has(i+1)||early.has(i+2)){
 if(lateSet.has(i)||lateSet.has(i+1)||lateSet.has(i+2))throw Error("mixed cone");
 const w=F(raw[i],raw[i+1],raw[i+2]);
 for(const x of early.get(i)??[raw[i]])for(const y of early.get(i+1)??[raw[i+1]])
 for(const z of early.get(i+2)??[raw[i+2]]){
  if(F(x,y,z)!==w)throw Error("early fold");local++;
 }
}
R[0]=raw;
for(let d=1;d<=D;d++)R[d]=Uint8Array.from({length:N-d},(_,i)=>Math.abs(R[d-1][i+1]-R[d-1][i]));
if(R.some(row=>row[0]>1))throw Error("pre-wall");
let maxMixed=0;
for(const [i,d] of out){const t=lifetime(i);if(!t||t>d)throw Error("late lifetime");maxMixed=Math.max(maxMixed,t);}
let u=R[D],reset=D;
if(u.some((x,i)=>x!==original[i]))throw Error("seed");
while(u.some(x=>x>1)){
 u=Uint8Array.from({length:u.length-1},(_,i)=>Math.abs(u[i+1]-u[i]));
 if(u[0]>1||++reset>112)throw Error("wall");
}
if(late.length!==54920||B.selected!==18709||B.triple!==922||B.J.filter(x=>x[1].length===4).length!==230||
   local!==116648||maxMixed!==108||reset!==112)throw Error("mixed replay");
```

## One-sided-frontier composition: 95,457 erased magnitudes

[Heraclitus's fixed live-frontier list](https://github.com/eliottcassidy2000/math/blob/f8651349f3fd4f0d5a247b80c67cb445d0f87ee7/research/heraclitus-gilbreath-row110-one-sided-live-frontier-eight-gap-bank.md) has 10,109 eight-gap blocks, with 80,872 late sites. Reserving distance two around all those sites leaves **14,585** additional independent row-two palettes (728 ternary, 189 quaternary), for **95,457** coarsened exact magnitudes. On the mixed lower representative, 91,031 early local assignments pass, every scheduled late block passes the original live-frontier checker, maximum extinction is 110, and the exact common seed is binary by 112. This is the exact patch-composition check, not a count of queries saved at discovery time and not an improvement on the larger interval-based banks.

```js
// Use blindDP above, and Heraclitus's bank, decodeStarts, fixture with his fixed maskText.
const starts=decodeStarts(maskText), late=starts.flatMap(s=>Array.from({length:8},(_,j)=>s+j)), lateSet=new Set(late);
const B=blindDP(262144,late), raw=fixture(starts), early=new Map(B.J);
for(const [i,A] of B.J)raw[i]=A[0];
let checks=0;
const F=(a,b,c)=>Math.abs(Math.abs(a-b)-Math.abs(b-c));
for(let i=0;i<raw.length-2;i++)if(early.has(i)||early.has(i+1)||early.has(i+2)){
 if(lateSet.has(i)||lateSet.has(i+1)||lateSet.has(i+2))throw Error("mixed");
 const w=F(raw[i],raw[i+1],raw[i+2]);
 for(const x of early.get(i)??[raw[i]])for(const y of early.get(i+1)??[raw[i+1]])for(const z of early.get(i+2)??[raw[i+2]]){
  if(F(x,y,z)!==w)throw Error("early");checks++;
 }
}
if(B.selected!==14585||B.triple!==728||B.J.filter(x=>x[1].length===4).length!==189||checks!==91031)throw Error("early bank");
const v=bank(raw,starts);
if(v.groups!==10109||v.marks!==80872||v.max!==110)throw Error("late bank");
```
