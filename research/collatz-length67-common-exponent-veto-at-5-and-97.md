# The last length-67 Collatz tape fails at 5 and 97 jointly

This is a cross-thread proof transfer on the fixed length-(32,32) pair, not a new reverse-length cutoff. The [published length-67 certificate](https://github.com/eliottcassidy2000/abstract-structures/blob/de2548d4823c17d699ea9aab8981218f5e6018d3/concepts/guarded-computation/collatz-third-fresh-square-join-67-prime-13121.md) uses prime 13,121 for its last tape at landing 4. In the same marked Pell model **5 and 97 together** already exclude that tape. Neither prime alone excludes it when the seed's phase may change between tests. This applies without assuming any table seam.

The two ternary exponent classes are 5,431,327,159 and 1,944,542,758 modulo 6,973,568,802. Retain those classes, all four integrality classes and all four dyadic classes. The period 4 suffices at 5, and period 96 at 97. The necessary square read at 5 allows only **e=0 mod 4**. The corresponding read at 97 allows only **e=85 mod 96**, which is **1 mod 4**. This is a contradiction on the shared exponent, even though both individual prime checks pass. Their different periods do not permit choosing different seeds. No claim about lengths above 67 follows just from this example.

## What transfers, exactly

- The [Gilbreath shared-middle envelope](https://github.com/eliottcassidy2000/math/blob/4a183928b3f33686d4ddc989a4650a94849884ec/research/gilbreath-four-five-input-parity-box-actual-wall-199999.md) optimizes the two outer inputs **after** fixing the middle ones. Here the shared input is the residue mod 4, not the full integer seed.
- The [corrected crown joint-shore test](https://github.com/eliottcassidy2000/math/blob/5cf45f72448958190de5865f20c27344c4c189b3/research/gilbreath-uniform-196-corrected-tariff-joint-shores.md) retains the same named intersection for both sides. Analogously, a tape should fail as soon as the intersection of two necessary local masks on a shared exponent register is empty.
- The [switching Smith witness envelope](https://github.com/eliottcassidy2000/absolute-shtuka/blob/410463695a152ed8c9152e470b0e44ef366c7abe5/sources/project04-switching-smith-minors-pruned-lower-envelope.md) distinguishes the local witnesses from the common lower constraints. We may change a prime used as a veto, but not the exponent satisfying all the reads. The [Moore-57 leakage test](https://github.com/eliottcassidy2000/math/blob/39265a1f19785dcbf134b04a4ce88691aa7af1ac/research/fermat-moore57-four-shore-odd-carry-sylvester-veto.md) uses the same discipline for its prescribed cross matrix, not just a list of admissible coordinates.

A reusable filter for open landings 4 and 5 is to project each prime's valid exponent residues onto the gcd of its period with another prime's, then intersect the masks. In the example this is one four-state register. An empty pair suffices to reject; nonempty pairs do not generally prove a shared global lift. This test retains the no-seam case.

## Replay

Use the arithmetic definitions in the [61-step engine](https://github.com/eliottcassidy2000/abstract-structures/blob/78783b0492138447b9696b81106d292f45a2fc85/concepts/guarded-computation/collatz-third-square-join-61-common-pell-phases.md) and `v_classes` family in the [65-step engine](https://github.com/eliottcassidy2000/math/blob/b5dfbe1e93754fa23791bde9b5051b7cd79b505b/research/collatz-third-square-join-exclusion-65-marked-prefix.md), omitting their enumeration and terminal drivers.

```js

const j=4,l=67,h=44,w="0011100011111110000110110110110110001111111101111101100111011010111";
let c=-7n,H=1n;
for(const b of w){c=2n*c-(b==="1"?H:0n);if(b==="1")H*=3n;}
const t=[j,l,h,String(c),w,7,String(27n*(2n**67n+H)),String(c-7n*H)];
const [F,A,B,ph]=v_classes(t);
const compat=(a,m,b,n)=>(a-b)%v_gcd(m,n)===0n;
const first=(a,m)=>ph.some(([q,d])=>
 compat(a,m,q,d)&&v_E.some(r=>
 compat(a,m,r,v_P-1n)&&compat(q,d,r,v_P-1n)&&v_ES.some(z=>
 compat(a,m,z,131072n)&&compat(q,d,z,131072n)&&compat(r,v_P-1n,z,131072n))));
const out=[];
for(const p of [5n,97n]){
 const d=p===5n?4n:96n,vals=[];
 if(v_pow(v_U,d,p).join()!=="1,0")throw Error("period");
 for(let e=0n;e<d;e++){
   if(!first(e,d))continue;
   const [,v]=v_mul(v_S,v_pow(v_U,e,p),p),x=v_mod((A*v*v+B)*F,p);
   if(x===0n||powmod(x,(p-1n)/2n,p)===1n)vals.push(Number(e));
 }
 out.push(vals);
}
if(JSON.stringify(out)!=="[[0],[85]]")throw Error("phase overlap");
if(out[1].some(e=>out[0].includes(e%4)))throw Error("joint obstruction");

```
