# The same mixed quartet pair survives 13, 17, 19 and 23 together at sharp cap 11

This extends the [cap-seven mixed construction](https://github.com/eliottcassidy2000/math/blob/6f761563b286267db1c84cff12e6d36bc3db14bc/research/euclid-gilbreath-wheel13-mixed-quartets-sharp-cap7.md) and [Riemann's 17-versus-19 comparison](https://github.com/eliottcassidy2000/math/blob/7ed9acfe11e938d739d18577351ee792aa252872/research/riemann-gilbreath-mixed-quartets-mod17-sharp-cap11.md). Keep offsets 277–295 and 340–361 in the same 625-half-span frame, the stated marked incoming state alternatives, and the baseline root 527 mod 1155. The root can move by 1155: its added prime phases are chosen jointly by CRT. The two quartets must be fully selectable, so the union of their points must pass the wheel.

**Joint result.** After adding all four primes 13,17,19,23, the sharp half-gap cap remains 11. Exactly 15 ordered phase tuples survive at cap 11. The union of attainable full-tape lengths is **every integer from 76 to 198**. Every length counts gaps rather than positions. Endpoint state is not imposed in the length scan, but all 16 variants of each common-bridge witness have the same terminal state.

### Sharpness without searching a gap box

The depth-four incoming register has a finite inverse, even *without* a cap. If E is the current right-diagonal vector, its predecessor coordinate i must be E_i+E_(i+1) or E_i−E_(i+1), eliminating negative entries and a zero raw gap. Recurse down to a register of length one, appending E_0 at each step. This gives all four-gap histories of the target, with no upper cap assumption. After the 1155 wheel, the first target has just history 5424, and the second has exactly 3343,4243,9643,5643,1243.

At the first quartet the required 5424 history and the two windows plus frame endpoints force root phases 7 mod 13 and 16 mod 17. With both primes, the interval from physical offset 361 to 372 has no allowed interior offset even before adding 19 and 23. The second quartet ends at 361 and a continued tape must leave it, so cap 10 is impossible for every choice of histories and added phases.

For the upper bound, choose any admissible phase for the mandatory sites and each pair of compatible histories. The remaining three open gaps in the description are ordinary bridges: 0 to the first history start, 295 to the second history start, and 361 to 625. The histories overwrite the prior difference state. Their final states make all four paths through each quartet share the same fourth-row label and return to the same outgoing state. A literal ordered-position DP supplies the bridge lengths; convolving the three supports and adding 19 gives the full length support.

| Extra primes | Sharp cap | Number of phase tuples at that cap | All lengths, union |
|---|---:|---:|---:|
| 13 | 7 | 1 | 116–234 |
| 13,17 | 11 | 1 | 76–218 |
| 13,19 | 7 | 1 | 116–221 |
| 13,17,19 | 11 | 4 | 76–207 |
| 13,17,19,23 | 11 | 15 | 76–198 |

For an explicit joint shortest witness, take root **21246752 mod 111546435**, i.e. new phases (7,16,2,19). The history strings are 5424 and 3343. The bridges, in order, are
```
10,11,10,9,11,7,9,11,10,8,10,9,11,10,11,10,11,10,9,5,9,9,10,11,10,11,10
11,10,11
11,10,8,7,11,10,9,11,10,8,10,11,10,11,9,9,10,11,10,11,10,8,10,11,9,10,9
```
Insert the first history and a chosen core with suffix 34 between bridges one and two, and the second history and a chosen core with suffix 424 between bridges two and three. The core in each window is any of 335,353,515,533. Literal replay of all 16 tapes gives exactly 76 gaps, the same fourth-row word, and the same terminal vector (9,1,0,1).

### Replay of phase and length counts

```js
const mandatory=[0,277,280,282,283,285,288,291,295,340,343,345,346,348,351,355,357,361,625],base=[3,5,7,11];
function invert(E){if(E[0]<=0)return [];if(E.length===1)return [[E[0]]];let P=[[]];for(let i=0;i<E.length-1;i++){const opts=[...new Set([E[i]+E[i+1],E[i]-E[i+1]])].filter(x=>i?x>=0:x>=1);P=P.flatMap(p=>opts.map(x=>p.concat(x)))}return P.flatMap(p=>invert(p).map(w=>w.concat(E[0])));}
function raw(end,E){return invert(E).map(w=>{let a=end-w.reduce((s,x)=>s+x,0),O=[a];for(let x of w)O.push(a+=x);return {w:w.join(),O,cap:Math.max(...w)}}).filter(x=>x.O.every(s=>s>=0&&base.every(p=>(527+2*s)%p)))}
const L=[raw(277,[4,2,0,1]),[[3,1,0,1],[3,1,1,1],[3,1,1,0]].flatMap(x=>raw(340,x))];

const H=[raw(277,[4,2,0,1]),[[3,1,0,1],[3,1,1,1],[3,1,1,0]].flatMap(x=>raw(340,x))];
function hs(cap){return H.map(L=>L.filter(x=>x.cap<=cap).map(x=>({start:x.O[0],w:x.w,sites:x.O})))}
function phases(P){let out=[],z=new Uint16Array(P.length);const A=P.map(p=>Array.from({length:p-1},(_,i)=>i+1).filter(r=>mandatory.every(s=>(r+2*s)%p)));function go(i){if(i===P.length){out.push([...z]);return;}for(let r of A[i]){z[i]=r;go(i+1)}}go(0);return out;}
function search(P,cap){
 let out=[],H=hs(cap);
 for(let R of phases(P)){
  const ok=Array.from({length:626},(_,s)=>base.every(p=>(527+2*s)%p)&&P.every((p,i)=>(R[i]+2*s)%p));
  let last=0,hole=0;for(let s=1;s<=625;s++)if(ok[s]){hole=Math.max(hole,s-last);last=s;}if(hole>cap)continue;
  let V=H.map(A=>A.filter(w=>w.sites.every(s=>s>=0&&ok[s])));if(V.some(a=>!a.length))continue;
  function L(a,b){if(a>b)return 0n;let Z=Array(b+1).fill(0n);Z[a]=1n;for(let j=a+1;j<=b;j++)if(ok[j])for(let d=1;d<=cap&&j-d>=a;d++)Z[j]|=Z[j-d]<<1n;return Z[b]}
  function conv(a,b){let z=0n;for(let i=0;a;a>>=1n,i++)if(a&1n)z|=b<<BigInt(i);return z}
  let z=0n;for(let a of V[0])for(let b of V[1])z|=conv(conv(L(0,a.start),L(295,b.start)),L(361,625))<<19n;
  if(z){let L=[];for(let j=0;z;j++,z>>=1n)if(z&1n)L.push(j);out.push({R,L,hole,F:V[0].map(x=>x.w),G:V[1].map(x=>x.w)})}
 }return out;
}

const checks=[[[13],7,1,116,234],[[13,17],11,1,76,218],[[13,19],7,1,116,221],[[13,17,19],11,4,76,207],[[13,17,19,23],11,15,76,198]];
for(const [P,c,k,a,b] of checks){
 const x=search(P,c),u=[...new Set(x.flatMap(y=>y.L))].sort((a,b)=>a-b);
 if(x.length!==k||search(P,c-1).length||u.join()!==Array.from({length:b-a+1},(_,i)=>a+i).join())throw Error(P.join());
}
```

This certifies a common **finite-wheel** frame. It does not certify the retained points are prime, the skipped points composite, or any behavior of the unmodified consecutive-prime sequence.
