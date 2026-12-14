# Exact deletion staircases below the two Fermat error ceilings

**Finite-exact, fixed distinct-slot banks.** Continue the [large-prime endpoint](https://github.com/eliottcassidy2000/math/blob/a20788c67636f3376146c93d75baaf48b67005c5/research/fermat_phase_physical_cut_cap_and_maximal_error_packing_20261214.md) and the [mixed-prime critical-cycle result](https://github.com/eliottcassidy2000/math/blob/5e8a5952f4f53e0a2a94cacc4b368a20da69acf2/research/fermat_phase_physical_ceiling_critical_cycle_packing_erdos_20261214.md). Keep the original marked slots at the primes used, including the two large-prime XOR additions. The mixed bank below retains **all** small-prime slots; the optimization is the number of large-prime omissions.

| Bank and target | Wrong replies | Exact maximum large-slot omissions, including slot 0 |
|---|---:|---:|
| Large only, quotient or full local phase | 68,356 | 33 |
| Large only, quotient or full local phase | 68,347 | 97 |
| Mixed, quotient | 68,398 | 17 |
| Mixed, quotient | 68,393 | 49 |
| Mixed, quotient | 68,388 | 81 |
| Mixed, quotient | 68,383 | 113 |
| Mixed, quotient | 68,378 | 145 |
| Mixed, quotient | 68,373 | 177 |
| Mixed, quotient | 68,368 | 209 |
| Mixed, quotient | 68,363 | 241 |

These results neither optimize the number of small-prime slots nor address primality. The mixed target is not the full CRT phase.

## Replace disjoint masks by complementary packets

Let M_h(k) be the set of the 64 oriented cyclic starting positions j where slot k differs at j and j+h. For h=14 or 28 each index represents a distinct undirected pair, and all 64 pairs cross quotient labels. The full-bank distances at those lags are d_14=136722 and d_28=136802. At lag 28, taking the same small phase for both endpoints is CRT-compatible, so its small bank adds **zero** to those constraints. For error count s the deletion capacity per critical edge is b=d_h−(2s+1). Every nonzero slot uses at least 18 units for h=14 or 20 units for h=28; raw slot 0 is the only free omission. Thus the maximum is at most 1+floor(64b/w), where w is the respective minimum positive size.

Multiplying k by 4 rotates M_h(k) by one time step. In a packet of slots k·4^(dt), 0≤t<64/d, each edge in residue r modulo d is used exactly as often as M_h(k) meets that residue. These load vectors add coordinate by coordinate. Taking a whole orbit is not needed: two different packets can be complementary.

* At lag 14 take d=4. The bases 257 and 1028 give (3,6,3,6) and (6,3,6,3). Their two packets contain 32 distinct slots and load each edge exactly 9 times. Two more disjoint complementary pairs, shown in the replay, raise this to 96 nonzero slots and load 27.
* At lag 28 take d=8. The bases 257 and 3500 give (2,2,1,2,2,4,3,4) and (3,3,4,3,3,1,2,1). Their 16 distinct slots load each edge exactly 5 times. Simultaneously rotating both packets through offsets 0 through 7 gives eight mutually disjoint complementary pairs. A second pair of underlying orbits supplies seven more pairs, all disjoint from the first eight. Take the first 1,3,…,15 pairs. At each corresponding b=5,15,…,75 this attains the counting upper bound.

Counting only the critical lag is necessary but not sufficient. The replay verifies every phase pair at all cyclic lags after deleting the displayed packets, and checks no marked slot was deleted. In the mixed case it credits 1211 only when the phases are in different mod-four residue classes, using the minimum small-bank distance proved in the mixed-prime source. For equal residues it credits zero. Every other obligation stays at least as far apart as the target.

The structural dictionary is a periodic incidence matrix: one column orbit is reduced to its loads on a subgroup's cosets, and complementary load vectors compose into an exactly constant covering. The coset counts forget which *named* edges a single slot covers. They predict the full packet, not an arbitrarily truncated one. This is the same marked-interface distinction as the [Moore matching-row chart](https://github.com/eliottcassidy2000/math/blob/26839eb051c8015f5ef3eb76d4f0646e285f426f/05-knowledge/results/chanpak_midpoint61_latin_20261125/LATIN-CYCLES.md): lifting local transport matters when a decision concerns individual sites, but a whole symmetry packet can be audited on coarse classes.

## Replay

```js
const p=274177,old=new Set([230600,211838,113579,173483,50230,213198,267043,42555,155399,94949,133547,135026]);const sq=new Uint8Array(p);
for(let j=0;j<p;j++)sq[j*j%p]=1;
const R=Array.from(sq,(_,k)=>{const x=(k+2)%p;return sq[(x*x%p+p-2)%p]});
const C=Array.from({length:64},(_,j)=>{let x=524288%p;while(j--)x=4*x%p;return x});
const bit=k=>C.map(c=>R[c*k%p]);
function packet(k,step){
 let x=k;
 const M=[];do{M.push(x);for(let t=0;t<step;t++)x=4*x%p;}while(x!==k);
 return M;
}
const expect=[0,137152,136766,137576,137056,137034,137516,137086,136848,136758,137226,136906,136892,137380,136722,137016,137060,137540,137306,137324,137034,136890,137516,137416,137412,137414,137352,137210,136802,137032,137314,137008,137176];
const dk=[0];
for(let h=1,q=4;h<=32;h++,q=4*q%p){
 let sum=0; for(let x=0,z=0;x<p;x++,z=(z+q)%p)sum+=R[x]^R[z];
 dk.push(sum);
}
if(dk.join()!==expect.join())throw Error("full-bank distance");
const mins={14:65,28:65};
for(let k=1;k<p;k++){
 const v=bit(k);
 for(const h of [14,28]){
  let w=0;for(let j=0;j<64;j++)w+=v[j]^v[(j+h)%64];
  mins[h]=Math.min(mins[h],w);
 }
}
if(mins[14]!==18||mins[28]!==20)throw Error("minimum positive support");
const results=[];
for(const lag of [14,28]){
 const Match={"14":[[257,1028],[4112,16448],[13735,54940],[219760,56509]],"28":[[257,3500],[1028,14000],[4112,56000],[16448,224000],[65792,73469],[263168,19699],[230141,78796],[98033,875],[3297,209100],[13188,13735],[52752,54940],[211008,219760],[21501,56509],[86004,226036],[69839,81613],[5179,52275]]}[lag], step=lag===14?4:8, base=dk[lag];
 const packets=Match.map(([x,y])=>[...packet(x,step),...packet(y,step)]);
 for(let count=1;count<=packets.length;count+=2){
  const B=count*(lag===14?9:5),K=packets.slice(0,count).flat();
  if(new Set(K).size!==K.length||K.some(k=>old.has(k)))throw Error("slot");
  const R=K.map(bit);let dmin=1e9, where=[];
  for(let h=1;h<=32;h++)for(let j=0;j<64;j++){
   let d=dk[h]+(lag===28&&h%4?1211:0);
   for(const v of R)d-=v[j]^v[(j+h)%64];
   if(d<dmin){dmin=d;where=[]}if(d===dmin)where.push([j,h]);
  }
  if(dmin!==base-B)throw Error(JSON.stringify({lag,count,B,dmin,where}));
  results.push({lag,B,s:(base-B-1)/2,omissions:K.length+1,critical:where.length});
 }
}
console.log(results);
```
