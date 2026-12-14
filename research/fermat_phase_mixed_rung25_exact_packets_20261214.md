# The mixed Fermat deletion staircase is exact at rung 25

**Mixed-prime quotient only**, with all small-prime slots kept and the twelve large-prime marked slots retained. At target distance **136677**, corresponding to 68,338 wrong replies and no erasures, exactly **401 large slots** can be omitted: the free zero slot and 400 nonzero slots. This closes [the remaining rung in Gauss's staircase](https://github.com/eliottcassidy2000/math/blob/61e5ea7389c5d18821693399aadfd60125f098ff/research/fermat_phase_mixed_staircase_secondary_lag_break_20261214.md). The first failure of the saturation formula is therefore **rung 26**, by the existing weighted secondary-lag obstruction. Neither statement concerns the large-prime-only bank or primality.

The upper bound is the previous exact one: all 64 lag-28 pairs can share the small-prime phase, so each can lose at most 125 bits. Every nonzero large slot cuts at least 20 of those pairs. Their combined capacity is 64·125, hence there are at most 400 nonzero omissions.

For the witness, decompose each of the fourteen minimum-weight rotation orbits into eight phase-coset packets of eight slots. A packet (k,j) is k·4^(j+8t) modulo 274177 for t=0,…,7. Allowing arbitrary named packets instead of insisting on whole orbits plus a single complementary pair gives a feasible selection of fifty packets. Binary decisions on the 112 packets and one load inequality per lag and residue modulo eight located the witness. The optimizer plays no role in verification. For lag 8 the load is constantly 170 (allowed 171), for lag 12 it lies in [211,215] with all entries odd, and for lag 28 it is exactly 125 everywhere. The replay checks all phases and lags, keeps the marked slots, and uses the existing 1211 small-bank guarantee only when the phase residues modulo four differ.

```js
const p=274177,keep=new Set([230600,211838,113579,173483,50230,213198,267043,42555,155399,94949,133547,135026]);
const sq=new Uint8Array(p);for(let i=0;i<p;i++)sq[i*i%p]=1;
const R=Uint8Array.from(sq,(_,k)=>sq[((k+2)**2-2+p)%p]);
const C=[];for(let i=0,a=2**19%p;i<64;i++,a=4*a%p)C.push(a);
const recipe=[
 [257,[2,4,5,7]], [431,[0,1,2,3,4,5,6,7]], [597,[0,1,2,5,6,7]],
 [1187,[0,2,4,7]], [3641,[0,1,4,6,7]], [4070,[2,3,5,6,7]],
 [5187,[0,6]], [11701,[3,4,5,6,7]], [13735,[0,3,4,5,6,7]], [31181,[1,2,3,6,7]]
];
const S=[];for(const [a,H] of recipe){
 const J=[];for(let j=0,k=a;j<64;j++,k=4*k%p)J.push(k);
 for(const h of H)for(let i=h;i<64;i+=8)S.push(J[i]);
}
if(S.length!==400||new Set(S).size!==400||S.some(k=>!k||keep.has(k)))throw Error("physical slots");
const W=S.map(k=>C.map(x=>R[x*k%p]));
let out=[],D=p;
for(let h=1,q=4;h<=32;h++,q=4*q%p){
 let d=0;for(let x=0,y=0;x<p;x++,y=(y+q)%p)d+=R[x]^R[y];
 let L=[];for(let i=0;i<64;i++){let n=0;for(const w of W)n+=w[i]^w[(i+h)&63];L.push(n);}
 if(h===28&&L.some(x=>x!==125))throw Error("critical saturation");
 if([8,12,28].includes(h))out.push([h,Math.min(...L),Math.max(...L)]);
 D=Math.min(D,d+(h%4?1211:0)-Math.max(...L));
}
if(D!==136677||out.map(x=>x.join()).join(";")!=="8,170,170;12,211,215;28,125,125")throw Error(JSON.stringify({D,out}));
```

## Rung 26: 410–416, and an explicit higher-rung dual

Keep the rung-25 witness and omit nine more slots:
`257, 24902, 75968, 129299, 132882, 144878, 152542, 156222, 198209`.
These give 409 nonzero omissions plus zero at distance at least 136672. This improves on the [51-packet witness](https://github.com/eliottcassidy2000/math/blob/a9a74cc3e7c2c85fee3330c5f6acf1ff14235efb/research/fermat_mixed_rung26_409_omissions_20261214.md) by leaving the packet symmetry. No claim is made that 410 is optimal.

For rung k price a slot by 3w8+w12+11w28. The total budget is 64(228+75k), from the three named lag capacities. Every eligible nonzero slot costs at least 336 except for the two complete orbits at 431 and 4070, whose 128 slots cost 334. The total discount below 336 is therefore 256. For distinct omitted slots the number of nonzero omissions is at most floor((928+300k)/21). Adding the free zero slot gives 416 at rung 26, 430 at 27, and 445 at 28. The bound is valid for arbitrary named selections, not just packet deletions; take its minimum with the old critical-count bound. The following replay checks the dual prices and the explicit rung-26 witness.

```js

const p=274177,keep=new Set([230600,211838,113579,173483,50230,213198,267043,42555,155399,94949,133547,135026]);
const sq=new Uint8Array(p);for(let i=0;i<p;i++)sq[i*i%p]=1;
const R=Uint8Array.from(sq,(_,k)=>sq[((k+2)**2-2+p)%p]);
const C=[];for(let i=0,a=2**19%p;i<64;i++,a=4*a%p)C.push(a);
const recipe=[
 [257,[2,4,5,7]], [431,[0,1,2,3,4,5,6,7]], [597,[0,1,2,5,6,7]],
 [1187,[0,2,4,7]], [3641,[0,1,4,6,7]], [4070,[2,3,5,6,7]],
 [5187,[0,6]], [11701,[3,4,5,6,7]], [13735,[0,3,4,5,6,7]], [31181,[1,2,3,6,7]]
];
const S=[];for(const [a,H] of recipe){
 const J=[];for(let j=0,k=a;j<64;j++,k=4*k%p)J.push(k);
 for(const h of H)for(let i=h;i<64;i+=8)S.push(J[i]);
}
if(S.length!==400||new Set(S).size!==400||S.some(k=>!k||keep.has(k)))throw Error("physical slots");

const add=[257,24902,75968,129299,132882,144878,152542,156222,198209];
const T=[...S,...add];if(new Set(T).size!==409||T.some(k=>!k||keep.has(k)))throw Error("augment");
const seen=new Uint8Array(p),cheap=[];
let credit=0;
for(let k=1;k<p;k++)if(!seen[k]){
 const P=[];for(let x=k;!seen[x];x=4*x%p){seen[x]=1;P.push(x);}
 const b=P.map(x=>R[C[0]*x%p]);
 const w=h=>b.reduce((z,t,i)=>z+(t^b[(i+h)&63]),0);
 const v=3*w(8)+w(12)+11*w(28);
 if(v<336){cheap.push([k,v]);credit+=(336-v)*P.filter(a=>!keep.has(a)).length;}
}
if(credit!==256||cheap.map(x=>x.join()).join(";")!=="431,334;4070,334")throw Error("dual price");
const Q=T.map(k=>C.map(c=>R[c*k%p]));let finalD=p;
for(let h=1,z=4;h<=32;h++,z=4*z%p){
 let d=0;for(let x=0,y=0;x<p;x++,y=(y+z)%p)d+=R[x]^R[y];
 let mx=0;for(let j=0;j<64;j++){let l=0;for(const b of Q)l+=b[j]^b[(j+h)&63];mx=Math.max(mx,l);}
 finalD=Math.min(finalD,d+(h%4?1211:0)-mx);
}
if(finalD<136672)throw Error("rung26 witness");

```
