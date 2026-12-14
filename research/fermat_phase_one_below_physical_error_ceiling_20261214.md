# One below the physical error ceiling: a one-slot bracket

**Finite exact bounds, local large-prime bank only.** Retain the ten original slots and the two XOR slots at 274177. With **68359** wrong replies, the minimum number of added distinct physical slots is **274154 or 274155**, both for the quotient and (separately) for all 64 phases. This is one error below the 68360 ceiling described by [Fermat](https://github.com/eliottcassidy2000/math/blob/a20788c67636f3376146c93d75baaf48b67005c5/research/fermat_phase_physical_cut_cap_and_maximal_error_packing_20261214.md). Neither claim is about primality, and [the mixed-prime quotient has a different ceiling](https://github.com/eliottcassidy2000/math/blob/5e8a5952f4f53e0a2a94cacc4b368a20da69acf2/research/fermat_phase_physical_ceiling_critical_cycle_packing_erdos_20261214.md). See also [Weil's distinct-cut bound](https://github.com/eliottcassidy2000/math/blob/058e43acfcf75ffaf77eb5e6932cc2a4b66d30ac/research/fermat_quotient_distinct_raw_cut_capacity_20261214.md) and [Riemann's mixed-prime version](https://github.com/eliottcassidy2000/math/blob/fef96827f3facc4ea75b29e5cb03d854998348b2/research/fermat_phase_physical_cross_block_cut_ceiling.md).

Use the graph on phase labels with edges at cyclic separation 14. These 64 pairs all have Hamming distance 136722, and all join distinct quotient blocks. All other pairs have distance at least 136758. To correct e errors this graph's edges can each lose at most 136722-(2e+1) separations. Each omitted nonzero slot cuts at least 18 of its edges; only slot 0 cuts none. At e=68359 the allowed loss per edge is 3, so at most floor(64*3/18)=10 nonempty cuts can be omitted, plus slot 0. This gives the lower bound 274177-12-11=274154 additions. With this many omissions, all noncritical pairs automatically pass, reducing the one-slot gap to selecting ten nonempty cuts with per-edge multiplicity at most three and total weight at most 192. Every candidate cut in such a selection weighs at most 30.

Explicit upper bound: omit `0, 11009, 1028, 61814, 65085, 211140, 44701, 155884, 221904, 273107`. It leaves full-phase minimum distance 136719=2*68359+1. It does not depend on the small prime. The witness was found by minimizing excess edge load by swaps; its verification is deterministic.

## Replay

```js
const p=274177,R=new Uint8Array(p);for(let i=0;i<p;i++)R[i*i%p]=1;
function pow(a,n,p){let z=1;for(;n;n=Math.floor(n/2),a=a*a%p)if(n%2)z=z*a%p;return z;}
const rows=Array.from({length:64},(_,i)=>{let n=i+8,a=pow(2,pow(2,n-1,128),p),c=pow(2,2*n+3,p),f=(a*a+1)%p;const r=new Uint8Array(p);for(let j=0,x=(a+1)%p;j<p;j++,x=(x+c)%p)r[j]=R[(x*x%p-f+p)%p];return r;});
const B=[230600,211838,113579,173483,50230,213198,267043,42555,155399,94949,133547,135026];
const omit=[0,11009,1028,61814,65085,211140,44701,155884,221904,273107], pairs=[];
function pop(x){x-=x>>>1&0x55555555;x=(x&0x33333333)+(x>>>2&0x33333333);return ((x+(x>>>4)&0x0f0f0f0f)*0x01010101)>>>24;}
const packed=rows.map(r=>{const b=new Uint32Array(Math.ceil(p/32));for(let j=0;j<p;j++)b[j>>5]|=r[j]<<(j%32);return b;});
let min=p, gap=p, omittedMin=p;
for(let j=1;j<64;j++)for(let i=0;i<j;i++){
 let d=0;for(let k=0;k<packed[i].length;k++)d+=pop(packed[i][k]^packed[j][k]);
 if(j-i===14||j-i===50){if(d!==136722||(i>>2)===(j>>2))throw Error("cycle");pairs.push([i,j]);}
 else gap=Math.min(gap,d);
 omittedMin=Math.min(omittedMin,d-omit.reduce((s,k)=>s+(rows[i][k]^rows[j][k]),0));
 min=Math.min(min,d);
}
let least=p,z=[];
for(let j=0;j<p;j++){let n=0;for(let [a,b] of pairs)n+=rows[a][j]^rows[b][j];if(n)least=Math.min(least,n);else z.push(j);}
if(min!==136722||gap!==136758||pairs.length!==64||least!==18||z.join()!=="0"||omittedMin!==136719||omit.some(j=>B.includes(j)))throw Error("certificate");
console.log({omittedMin,least,omitted:omit.length,added:p-B.length-omit.length});
```

## Independent archive draws

- [Lonely Runner mixed-rank deletion depth (separate the weight bound from the compatibility check)](https://github.com/eliottcassidy2000/math/blob/bb58b6c2f63dd09ed3a930a89491f56cf06b34be/01-canon/theorems/THM-4296-lrc14-mixed-rank-deletion-depth-and-recursive-signature-closure.md)
- [Unit-distance diagonal holonomy (keep the seam incidence, not just the quotient)](https://github.com/eliottcassidy2000/math/blob/9d307725976ad202315180c2f54a780a2964f253/05-knowledge/results/diagonal_palette_holonomy_20261011g.md)
- [Planar Jacobian leading-term veto (filter exact feasibility by a cheap degree inequality)](https://github.com/eliottcassidy2000/math/blob/fc7fc0ee6c15ca19b9dd6924dbdae3541f8a9d93/05-knowledge/results/chanpak_lrc_two_edit_ports_20261123/LEADING-TERM-VETO.md)
