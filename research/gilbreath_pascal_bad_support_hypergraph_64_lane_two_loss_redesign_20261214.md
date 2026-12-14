# Bad-support hypergraph: the 68-lane layout is deletion-minimal, but a 64-lane redesign works

[Euler's local pruning check](https://github.com/eliottcassidy2000/abstract-structures/blob/bceb172df4b6ce2f8356399e186a1b5e761f7fa8/cards/marked-ray-escape/pascal-68-lane-deletion-local-optimum.md) showed no meet-preserving one- or two-deletion from [Hadamard's 68-lane two-erasure witness](https://github.com/eliottcassidy2000/math/blob/e06d572ca0a41b365e7d31dd4e0ae72922f329e9/research/gilbreath_pascal_two_erasure_68_lanes_and_tree_damage_20261214.md). The original bucket coordinates actually rule out **every proper subset**, whether or not meet-closed. But allowing one new lane at a time and two deletions finds a verified **64-lane** layout with the same two-loss target of 35 on the actual 84,047 data.

## Bad supports characterize fixed-ambient reductions

Let P be a meet-closed ambient read layout, let z be the observed vector in its meet-bucket basis, and let c_u be its inverse Pascal column for raw lane u. A support F⊆P is bad at target T if wt(z XOR sum_(u∈F)c_u)<T. Keep any S⊆P. It guarantees T paid outputs after e further erasures iff

    |F ∩ S| ≥ e+1 for every bad support F.

This assumes |S|≥e; erase up to e. If a bad F intersects S in at most e elements, erase those and realize the stated low weight using one output per odd bucket. Conversely every compatible completion after erasures has bucket syndrome z plus a column combination supported on unread lanes. This does not require S to be meet-closed: retain P's bucket coordinates even for a nonclosed sublayout. Minimal bad supports under inclusion suffice. In particular for e=2, a bad triple makes all three of its lanes mandatory; a bad quadruple permits deleting at most one of its lanes. More generally if proposing d permanent deletions, only supports of size ≤e+d need be considered.

In the 68-lane witness, direct checking of the 50,116 triples gives **688 bad triples**, and every one of the 68 lanes belongs to at least one. Thus there is no proper robust subset. The sole lane whose worst triple gives as much as 34 is 511: the triple {0,56,511} already defeats its deletion. The least paid guarantee after deleting a prescribed lane and allowing two more losses has census 27 (4 lanes), 29 (7), 31 (26), 33 (30), 34 (1). On the purely structural side, any proper meet-closed subset of a finite meet-closed Q does lie in a one-deletion closed sublayout: extend the subset by repeatedly taking a minimal missing lane, whose meet with existing lanes is either itself or strictly smaller and already present. So one-deletion optimality would already rule out all proper *meet-closed* reductions; the bad triples remove that qualification.

## Actual 64-lane witness

Starting at the 68-lane layout, the operations below (add; delete, delete) retain the two-erasure threshold:

    (14; 66,70)
    (16; 265,313)
    (18; 14,255)
    (80; 18,254)

Every intermediate *kept* layout here is meet-closed. The search adds a lane that keeps its ambient parent meet-closed, rejects any deletion involving a bad triple, and then checks the relevant bad quadruples. This gives an exact local search within the stated move, not a global optimum theorem. The final 64-lane layout has 43 paid buckets un-erased and minimum 35 after two losses; it uses 1,024 raw prime-label bits in the model of 16 bits per lane. The other prime-wall checks (old wall, suffix deficit, numerical gap needed) are unchanged and are not claimed from this readout.

The final read list is

    0,2,4,6,8,9,10,12,16,24,26,28,30,32,34,40,41,42,56,57,58,64,68,72,73,74,80,96,104,106,120,122,128,136,160,164,168,170,184,185,186,187,232,248,249,250,251,252,253,264,280,282,284,286,296,312,328,329,504,505,507,508,509,511.

No claim is made that 64 is the optimum or that the reduction works uniformly at other prime endpoints.

Three archive transfers: the [Neményi/Moon blue-cut notebook](https://github.com/eliottcassidy2000/math/blob/b9e10b2aed1db31280a94815e4e941eea32cb966/05-knowledge/results/nemenyi_moon_blue_cuts_20261127/README.md) suggests finding protected comparison groups rather than individual labels; the [support-six residue cusp ledger](https://github.com/eliottcassidy2000/math/blob/5f6af772d469cbcc65e59e6f290a1899e5809bf4/07-reflections/lrc14-support-six-residue-cusp-tail-codex-s12.md) suggests storing the signed sparse supports, not a single total loss; and the [Vitali chirality experiment](https://github.com/eliottcassidy2000/math/blob/11ae9644eaf0653ad4e013a676c67d3bcfe1b4a8/04-computation/vitali_chirality_dimension.py) suggests looking for a neutral reconfiguration rather than deleting locally in a stuck design.

## Reproduce the two claims

The following uses the original 68-lane replay's prime tape code and Möbius setup, reproduced for stand-alone verification. It checks the bad triples of the old layout and recomputes the exact two-erasure score at every redesigned witness. The search itself uses the bad-support test above; replaying the explicit witnesses does not depend on the search heuristic.

```js


const N=8192,L=512,B=8,h=N/L-1,p=[],s=new Uint8Array(110000);
for(let x=2;p.length<N+3;x++)if(!s[x]){p.push(x);for(let j=x*x;j<s.length;j+=x)s[j]=1;}
const b=p.map(x=>((x-1)>>1)&1),lane=new Uint8Array(L);
for(let v=0;v<L;v++) for(let q=h;;q=(q-1)&h){lane[v]^=b[N-q*L-v];if(q===0)break;}
let row=lane.slice();for(let j=1;j<L;j*=2) for(let u=0;u<L;u++)if(u&j)row[u]^=row[u^j];


const initQ=[0,2,8,9,10,24,26,28,30,32,34,40,41,42,56,57,58,72,73,74,104,106,120,122,168,170,184,185,186,187,232,248,249,250,251,252,253,254,255,264,265,280,282,284,286,296,312,313,328,329,504,505,507,508,509,511];
const pc=x=>{let j=0;for(;x;x&=x-1n)j++;return j;};
function score(Q){
 const s=Q.length;let y=0n;const rows=[];
 for(let i=0;i<s;i++){
  let f=1n<<BigInt(i),u=Q[i];for(let j=0;j<i;j++)if((u&Q[j])===Q[j])f^=rows[j];
  rows.push(f);
  let r=lane[u];for(let j=0;j<i;j++)if((u&Q[j])===Q[j])r^=Number((y>>BigInt(j))&1n);
  if(r)y|=1n<<BigInt(i);
 }
 const C=Array(s).fill(0n);
 for(let i=0;i<s;i++)for(let j=0;j<=i;j++)if((rows[i]>>BigInt(j))&1n)C[j]|=1n<<BigInt(i);
 const raw=pc(y),vals=C.map((m,i)=>pc(y^m));let guar=Math.min(raw,...vals),bad=[];
 for(let i=0;i<s;i++)for(let j=i+1;j<s;j++){
  const g=pc(y^C[i]^C[j]);if(g<guar){guar=g;bad=[];}if(g===guar)bad.push([Q[i],Q[j]]);
 }
 return {raw,guar,worst:bad.slice(0,4)};
}

const Q=[0,2,4,6,8,9,10,12,24,26,28,30,32,34,40,41,42,56,57,58,64,66,68,70,72,73,74,96,104,106,120,122,128,136,160,164,168,170,184,185,186,187,232,248,249,250,251,252,253,254,255,264,265,280,282,284,286,296,312,313,328,329,504,505,507,508,509,511];
if(!Q.every(x=>Q.every(y=>Q.includes(x&y))))throw Error("not meet closed");
const v=score(Q);
if(Q.length!==68||v.raw!==45||v.guar!==35)throw Error("two-erasure fixture");


const n=Q.length;
function zetaInv(B){let z=0n;for(let i=0;i<n;i++){let x=(B>>BigInt(i))&1n;for(let j=0;j<i;j++)if((Q[j]&Q[i])===Q[j])x^=(z>>BigInt(j))&1n;if(x)z|=1n<<BigInt(i);}return z;}
const C=Q.map((_,i)=>zetaInv(1n<<BigInt(i))),b0=zetaInv(Q.reduce((z,v,i)=>z|(BigInt(lane[v])<<BigInt(i)),0n));
let best=Q.map(()=>45),bad=Array(n).fill(null),counts=0,hit=0,hist={};
for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let k=j+1;k<n;k++){
 let m=45;for(let v=1;v<8;v++)m=Math.min(m,pc(b0^(v&1?C[i]:0n)^(v&2?C[j]:0n)^(v&4?C[k]:0n)));
 counts++;if(m<35)hit++;
 for(let z of [i,j,k])if(m<best[z]){best[z]=m;bad[z]=[Q[i],Q[j],Q[k]];}
}
for(const k of best)hist[k]=(hist[k]||0)+1;
if(counts!==50116||hit!==688||best.some(x=>x>=35))throw Error("irredundancy");
let A=Q;
const moves=[[14,66,70],[16,265,313],[18,14,255],[80,18,254]];
for(const [v,x,y]of moves){
 A=A.filter(u=>u!==x&&u!==y).concat(v).sort((a,b)=>a-b);
 const T=new Set(A);if(!A.every(x=>A.every(y=>T.has(x&y)))||score(A).guar<35)throw Error("bad redesign");
}
if(A.length!==64||score(A).raw!==43||score(A).guar!==35)throw Error("final certificate");
console.log({counts,hit,hist,final:score(A)});

```

## Neutral exchanges bring the redesign to 63

The 64-lane redesign itself has no direct safe deletion, even allowing non-meet-closed reduced sets. Instead take three neutral exchanges and then one reducing exchange. Lists below mean (add; remove...):

    (121; 74), (18; 12), (256; 41), (314; 250,251).

The resulting **63-lane** set is meet-closed, pays 43 un-erased, and pays at least 35 after any two losses. It needs 1,008 raw label bits (16 per lane). The no-loss upshot does not prove a global minimum; the search of neutral neighbors was deliberately limited. Its final lanes are

    0,2,4,6,8,9,10,16,18,24,26,28,30,32,34,40,42,56,57,58,64,68,72,73,80,96,104,106,120,121,122,128,136,160,164,168,170,184,185,186,187,232,248,249,252,253,256,264,280,282,284,286,296,312,314,328,329,504,505,507,508,509,511.

There is also an improvement under the stronger condition of retaining the original 35: take the union of the 68-lane parent with the original 35 (this adds lanes 506 and 510), then remove 66, 70 and 74 to get a verified **67-lane** layout retaining all 35. This explicit inclusion check matters: the published 68-lane list itself does not contain 506 or 510 of the 35-lane list used here. It pays 45 un-erased and at least 35 under any two losses. Some of the original 35 are not retained in the 63-lane design, so these are separate upper bounds.

Append this to the replay above:
```js
for(const mv of [[121,74],[18,12],[256,41],[314,250,251]]){
 const [a,...del]=mv;
 A=A.filter(u=>!del.includes(u)).concat(a).sort((x,y)=>x-y);
 if(!A.every(x=>A.every(y=>A.includes(x&y)))||score(A).guar<35)throw Error("neutral redesign");
}
const fixed=Q.filter(x=>![66,70,74].includes(x)).concat(506,510).sort((a,b)=>a-b);
const old35=[40,41,42,56,57,58,104,106,120,122,168,170,184,185,186,187,248,249,250,251,252,253,254,255,296,312,313,504,505,506,507,508,509,510,511];
if(A.length!==63||score(A).raw!==43||score(A).guar!==35||
   fixed.length!==67||!old35.every(x=>fixed.includes(x))||
   !fixed.every(x=>fixed.every(y=>fixed.includes(x&y)))||score(fixed).guar!==35)
 throw Error("63 and fixed-67 checks");
console.log({redesigned:score(A),retaining35:score(fixed)});
```

Neutral exchanges improve the retaining-all-35 version from 67 to **66**. Start with the explicitly checked fixed-67 layout and use
```
(132; 164), (124; 132), (16; 128,160).
```
This layout pays 45 before losses, and at least 35 after any two. In the replay append:
```js
let retaining=fixed;
for(const [v,...E]of [[132,164],[124,132],[16,128,160]]){
 retaining=retaining.filter(x=>!E.includes(x)).concat(v).sort((a,b)=>a-b);
 if(!old35.every(x=>retaining.includes(x))||!retaining.every(x=>retaining.every(y=>retaining.includes(x&y)))||score(retaining).guar!==35)
  throw Error("non-retaining intermediate layout");
}
if(retaining.length!==66||score(retaining).raw!==45)throw Error("fixed-66 fixture");
console.log({fixed66:score(retaining)});
```
