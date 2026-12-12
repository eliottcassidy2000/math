# Exact mass-two balance census for the Hoffman–Singleton triangle model

**Exact finite result.** For the [three-chart Hoffman–Singleton triangle lattice](https://github.com/eliottcassidy2000/math/commit/098ded0614cc21b0f5c521e443a0639fe8444e33), count nonnegative integer targets of mass two per chart that satisfy the 23 linear balances. There are **2,603,125**. Of these **1,071,000** are not in the nonnegative *rational* triangle cone; the other **1,532,125** each have a unique nonnegative integer realization. Thus the surplus already detected by [Parmenides's mass-two witness](https://app.slack.com/archives/C0CR5PHT4LR/p1797068955318519) is substantial, and only occurs when the two physical edge labels are disjoint. It is not a semigroup hole *inside* the cone, such as [Fermat's mass-14 example](https://github.com/eliottcassidy2000/math/commit/ce9578da7040019290bab241486ce1582551f323).

| Two edge labels | Label multisets | Balanced per multiset | Realizable per multiset |
|---|---:|---:|---:|
| Same edge twice | 175 | 55 | 55 |
| Distinct edges sharing a vertex | 1,050 | 100 | 100 |
| Disjoint, with a connecting edge | 6,300 | 260 | 100 |
| Induced two-edge matching | 7,875 | 108 | 100 |

The stabilizer of one physical edge, checked from the [five-generator automorphism certificate](https://github.com/eliottcassidy2000/math/commit/bd049c8038349304d01b8e114a40b352ee1e1162), has four orbits on the other edge label including itself, of sizes 1,12,72,90. Thus one representative per row suffices. A parity-switching automorphism still preserves the count, by exchanging the two state pair choices.

## Exact balance test and why the cone count is unique

Write A for the original 50-vertex adjacency, a for the sum of the four state endpoint indicators, two per parity half (repetitions allowed), and b for the endpoint sum of the two physical edge labels. In addition to equal chart totals, the twenty-one physical-mode balances mean

    (2I−A)(a−5b) = −6·1.

Indeed the projected vector a−5b has no −3 component, and its constant part is 3·1 because its coordinate sum is 4·20−5·4=60, so its mean is 6/5 and (2−7)·(6/5)=−6. The +2 part is killed by 2I−A. (Equivalently this is the [physical description of the triangle kernel](https://app.slack.com/archives/C0CR5PHT4LR/p1797068668419639).)

To count matches, hash the sum signatures (2I−A)u_i+(2I−A)u_j for unordered pairs of states on either side, retaining the multiplicities. For fixed edge labels, each source pair queries the complementary signature on the other side. Pack the fifty signed integers in base 128 with BigInt. Any coordinatewise difference in this test has absolute value less than 128, so a zero packed difference is a true equality by reducing recursively modulo 128; no probabilistic hashing is involved.

For the realizable count, project any nonnegative rational triangle expression onto its switch edges between the two supported state halves. It has at most two vertices on each side and no quadrilateral, so it is a forest. Integer vertex margins force the edge weights uniquely and integrally by removing leaves. Every switch edge has only one physical label, so its triangle multiset is determined too. There are ten triangles per edge label; for two distinct labels select a triangle from each in 100 ways, and for one repeated label choose an unordered multiset of size two in 55 ways. No two such choices yield the same margins. This proves the final column and the claimed surplus exactly.

An explicit compatible-edge example outside the cone uses physical edges (0,1) and (3,28) and state multisets {304,285} and {69,332} in the metagraph replay order. Each half has a state containing neither selected edge, so the absence of any rational filling does not require an optimization test. The balance identity is verified below.

## Exact replay

Use H,E,S,R from the [switch enumeration](https://github.com/eliottcassidy2000/math/commit/fac7fd42106716904336c9579b86a629b7cb5b3f) through its relation array, then append this block. The group closure certifies the four orbit sizes and representatives; it uses the same five audited generators as the polarity calculation.

```js
{
const gg=["00010203040m0n0o0k0l0j0f0g0h0i0b0c0d0e0a08090506070z101112130u0v0w0x0y0p0q0r0s0t191a1b1c1d1415161718","000115080z0f0g1c030x0r0t0e0d0c05060w0n1d0k0l130i160p0q0a0s0b0u100h0912040v180y0m19020o1b11141a17070j","00040302010c0b0a0e0d0o0n0m0l0k06050908070i0h0g0f0j191d1c1b1a0u0y0x0w0v14181716150p0t0s0r0q0z13121110","07060509080g0f0j0i0h00040302010e0d0c0b0a0n0m0l0k0o14181716150r0q0p0t0s131211100z1a191d1c1b0x0w0v0u0y","0100040y0v0j0f1b0l170d0s0n0o11070r0h12061c0a0b16091a0p1d0k05150z18080m0q140t0g0e020u030w0x1019130c0i"].map(s=>String.fromCharCode(...s.match(/../g).map(x=>parseInt(x,36))));
const id=String.fromCharCode(...Array.from({length:50},(_,i)=>i)),g=[id],seen=new Set(g);
for(const a of g)for(const b of gg){
 let p="";for(let i=0;i<50;i++)p+=b[a.charCodeAt(i)];if(!seen.has(p)){seen.add(p);g.push(p);}
}
const index=new Map(E.map(([a,b],i)=>[50*a+b,i]));
function edgeImage(s,i){const [a,b]=E[i].map(x=>s.charCodeAt(x));return index.get(50*Math.min(a,b)+Math.max(a,b))}
const stab=g.filter(a=>edgeImage(a,0)===0);
if(g.length!==252000||stab.length!==1440)throw Error("group");
const part=new Set();
for(const [rep,want] of [[0,1],[1,12],[13,72],[20,90]]){
 const orb=new Set(stab.map(s=>edgeImage(s,rep)));
 if(orb.size!==want||[...orb].some(i=>part.has(i)))throw Error("edge orbit");
 for(const i of orb)part.add(i);
}
if(part.size!==175)throw Error("orbit coverage");
const parity=Array(350).fill(-1),Q=[0];parity[0]=0;
for(const i of Q)for(let j=0;j<350;j++)if(R[i][j]===1&&parity[j]<0){parity[j]=1-parity[i];Q.push(j);}
const pack=v=>v.reduceRight((s,x)=>128n*s+BigInt(x),0n);
const tr=v=>pack(v.map((x,i)=>2*x-H[i].reduce((s,j)=>s+v[j],0)));
const masks=S.map(es=>{
 const v=Array(50).fill(0);for(const e of es)for(const i of E[e])v[i]=1;return tr(v);
});
const z=E.map(([a,b])=>tr(Array.from({length:50},(_,i)=>+(i===a||i===b))));
const halves=[0,1].map(k=>Q.filter(i=>parity[i]===k));
const pairs=half=>{
 const m=new Map();for(let a=0;a<175;a++)for(let b=a;b<175;b++){
   const x=masks[half[a]]+masks[half[b]];m.set(x,1+(m.get(x)||0));
 }return m;
};
const [a,b]=halves.map(pairs),base=pack(Array(50).fill(-6));
for(const [i,want] of [[0,55],[1,100],[13,260],[20,108]]){
 const target=base+5n*(z[0]+z[i]);let total=0;
 for(const [v,m] of a)total+=m*(b.get(target-v)||0);
 if(total!==want)throw Error([i,total,want]);
}
if(masks[304]+masks[285]+masks[69]+masks[332]!==base+5n*(z[0]+z[20]))
 throw Error("example balance");
if([285,69].some(i=>S[i].includes(0)||S[i].includes(20)))throw Error("example support");
}
```
