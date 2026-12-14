# Lag-28 parity charges the mixed deletion budget

For the mixed phase quotient keep all small-prime probes and all twelve marked large-prime probes. At target distance 136802−5k, the bound counts large-prime omissions including zero. Parity strengthens the three-lag integer price envelope: rung 29 is at most **458**, rung 31 at most **487**, and rung 35 at most **543**. The replay gives 89 improved bounds through rung 300 compared with the uncorrected envelope from the price grid 1≤a≤10, 0≤b≤10, 1≤c≤30. This does not assert an optimum or primality.

Use the [CRT rectangular handoff](https://github.com/eliottcassidy2000/abstract-structures/blob/c9e4bf1f9a2d21c1f43d11193043f9bc74aabb5d/abstract-concepts/fermat-phase-quotient/crt-residue-rectangular-handoff.md). At lags 8,12,28 the small words can agree, so every named deleted-cut load L_h(i) satisfies L_h(i)≤c_h=δ_h+5k, with δ=(46,90,0). Write D_h(i)=c_h−L_h(i) for the nonnegative integer deficit.

Let B(i) be the XOR of the omitted columns at phase i. The parity of L_h(i) is exactly B(i) XOR B(i+h); this keeps the single common phase mark after the separate aggregate loads forget it. Index each of the four lag-28 cycles in its own forward order t∈Z/16Z. Lag 8 is two backward steps in that order, and lag 12 is five forward steps (−56≡8, 140≡12 mod 64). At odd k all three capacities are odd. With E=D₍₂₈₎ mod 2, telescoping gives

    D₈(t)  mod 2 = 1 XOR E(t−1) XOR E(t−2)
    D₁₂(t) mod 2 = E(t) XOR E(t+1) XOR ... XOR E(t+4).

E has even weight on each cycle because 16c₂₈ is even and every cut hits a cycle an even number of times. Hence for price (a,b,c), a universally valid spare budget is four times the minimum of a·wt(D₈ mod2)+b·wt(D₁₂ mod2)+c·wt(E) over one even word. The seven coordinatewise nondominated triples are (16,0,0),(14,2,2),(12,4,2),(12,2,4),(8,4,4),(4,2,6),(0,8,8). In particular wt(D₈ mod2)≥16−2wt(E) gives a quick analytic charge of 64a whenever c≥2a. The full list also applies to c<2a. Subtract the charge **before** buying the cheapest distinct physical slots, as in the [tuned price scan](https://github.com/eliottcassidy2000/math/blob/fb3091e2429f7fa0e11b23aae7a6619f349d2d37/research/fermat_mixed_staircase_tuned_named_lag_duals_20261214.md). This uses named cycle equations, not a new aggregate lag or a packet symmetry assumption.

The script checks each listed bound directly; the price search is not part of any certificate.

```js
const p=274177, keep=new Set([230600,211838,113579,173483,50230,213198,267043,42555,155399,94949,133547,135026]);
const sq=new Uint8Array(p);for(let i=0;i<p;i++)sq[i*i%p]=1;
const R=Uint8Array.from(sq,(_,k)=>sq[((k+2)**2-2+p)%p]);
const C=[];for(let j=0,x=2**19%p;j<64;j++,x=4*x%p)C.push(x);
const H=[8,12,28], delta=H.map(h=>{let z=1;for(let j=0;j<h;j++)z=4*z%p;
 let d=0; for(let t=0,u=0;t<p;t++,u=(u+z)%p)d+=R[t]^R[u];return d-136802;});
if(delta.join()!=="46,90,0")throw Error("distance");
const seen=new Uint8Array(p), Q=[];
for(let k=1;k<p;k++)if(!seen[k]){
 let x=k,n=0;for(let j=0;j<64;j++,x=4*x%p){if(seen[x])throw Error("short orbit");seen[x]=1;n+=!keep.has(x);}
 if(x!==k)throw Error("rotation");
 const w=C.map(c=>R[c*k%p]);
 Q.push([n,...H.map(h=>w.reduce((s,v,i)=>s+(v^w[(i+h)&63]),0))]);
}
let P=new Set();for(let m=0;m<65536;m++){let t=0,a=0,b=0;
 for(let i=0;i<16;i++){t+=m>>i&1;a+=1^((m>>((i+15)&15)&1)^(m>>((i+14)&15)&1));let z=0;for(let j=0;j<5;j++)z^=m>>((i+j)&15)&1;b+=z;}
 if(t%2===0)P.add(289*t+17*a+b);
}
let F=[...P].map(x=>[Math.floor(x/17)%17,x%17,Math.floor(x/289)]);
F=F.filter(x=>!F.some(y=>x!==y&&y.every((v,i)=>v<=x[i])));
if(JSON.stringify(F)!=="[[16,0,0],[14,2,2],[12,4,2],[12,2,4],[8,4,4],[4,2,6],[0,8,8]]")throw Error("frontier");
const cert=[[29,3,1,11,192,458],[31,3,1,9,192,487],[35,3,1,7,192,543],[39,3,1,7,192,598],[43,3,1,7,192,653],[47,2,1,6,128,708],[51,2,1,5,128,763],[53,2,1,5,128,790],[55,5,2,11,320,817],[57,5,2,11,320,844],[65,3,3,10,192,952],[69,3,3,10,192,1005],[73,1,1,3,64,1058],[75,1,1,3,64,1084],[81,1,1,3,64,1163],[83,1,1,3,64,1189],[85,1,1,3,64,1215],[91,1,1,3,64,1294],[93,1,1,3,64,1320],[95,4,3,9,256,1346],[97,2,2,5,128,1372],[99,2,2,5,128,1398],[101,2,2,5,128,1424],[109,5,4,10,320,1527],[111,4,3,7,256,1553],[115,5,4,9,320,1604],[119,5,4,9,320,1655],[121,6,5,11,384,1680],[125,3,3,5,192,1731],[127,3,3,5,192,1756],[133,1,1,2,64,1832],[135,1,1,2,64,1857],[137,1,1,2,64,1882],[139,1,1,2,64,1907],[141,1,1,2,64,1932],[163,2,2,3,120,2207],[165,2,2,3,120,2232],[167,2,2,3,120,2257],[169,2,2,3,120,2282],[171,2,2,3,120,2307],[173,2,2,3,120,2332],[181,2,2,3,120,2431],[183,2,2,3,120,2456],[187,2,2,3,120,2505],[191,3,3,4,168,2554],[193,2,2,3,120,2579],[197,2,2,3,120,2628],[199,2,2,3,120,2653],[201,9,8,11,472,2677],[203,2,2,3,120,2702],[205,3,3,4,168,2726],[209,3,3,4,168,2775],[213,3,3,4,168,2824],[215,8,9,11,464,2848],[217,3,3,4,168,2873],[219,3,3,4,168,2897],[223,3,3,4,168,2946],[225,4,4,5,216,2970],[229,4,4,5,216,3019],[231,4,4,5,216,3043],[235,4,4,5,216,3092],[237,4,4,5,216,3116],[243,4,4,5,216,3189],[245,9,10,12,512,3213],[249,4,4,5,216,3262],[251,8,9,11,464,3286],[255,1,1,1,48,3335],[257,1,1,1,48,3359],[259,1,1,1,48,3383],[261,1,1,1,48,3407],[263,1,1,1,48,3431],[265,1,1,1,48,3455],[267,1,1,1,48,3479],[269,1,1,1,48,3503],[271,1,1,1,48,3527],[273,1,1,1,48,3551],[275,1,1,1,48,3575],[277,1,1,1,48,3599],[279,1,1,1,48,3623],[281,1,1,1,48,3647],[283,1,1,1,48,3671],[285,1,1,1,48,3695],[287,1,1,1,48,3719],[289,1,1,1,48,3743],[291,1,1,1,48,3767],[293,1,1,1,48,3791],[295,1,1,1,48,3815],[297,1,1,1,48,3839],[299,1,1,1,48,3863]];
for(const [k,a,b,c,loss,want] of cert){
 if(!(k%2)||4*Math.min(...F.map(([u,v,z])=>a*u+b*v+c*z))!==loss)throw Error("loss");
 let spend=64*(a*(46+5*k)+b*(90+5*k)+c*5*k)-loss,n=0;
 const hist=new Uint32Array(64*(a+b+c)+1);for(const [m,u,v,z] of Q)hist[a*u+b*v+c*z]+=m;
 for(let j=0;j<hist.length;j++)if(hist[j]){let q=j?Math.min(hist[j],Math.floor(spend/j)):hist[j];spend-=j*q;n+=q;if(q<hist[j])break;}
 if(n+1!==want)throw Error([k,n+1,want]);
}
console.log({certificates:cert.length,initial:cert.slice(0,5),last:cert.at(-1)});

```
