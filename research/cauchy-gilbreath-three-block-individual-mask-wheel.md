# The 156-site three-block period costs 1.644789779… for individual masks

For the [three-block wheel](https://github.com/eliottcassidy2000/math/blob/1ede1ef75c641ebfcca5f0543995d1f74c08ff15/research/cauchy-gilbreath-three-block-two-fold-wheel.md), the exact full-union exponent is 1.6814439148… per hidden bit. Requiring every mask to be admissible **separately**, with common scaling but possibly different translates, lowers the exponent to **119034006097/72370346400 = 1.64478977949…**. This prices the small three-block template, not [Hadamard's faster heterogeneous full-union template](https://github.com/eliottcassidy2000/math/commit/401f8a6a07a52cc83f77cb8ad59c683b60165be2) or the best possible geometry.

## The two displacements must be kept distinct

The period is P=156. The fixed anchor types are (0,4,14,22,32,48,58,66,76,80,94,142); the three switch start-and-length pairs are (15,6), (59,6), and (113,10). As in [Parmenides's alternating-mask calculation](https://github.com/eliottcassidy2000/abstract-structures/commit/f465b294e9b1057c55653bbf5ce7fd51325748cb), view switches as different physical edges and saturating a wheel as assigning one endpoint to each edge to cover every unanchored vertex. A connected component permits this iff it has an anchor or a cycle (parallel edges count as a two-cycle). Orient an anchored spanning tree away from an anchor; without an anchor orient a cycle cyclically and a spanning forest away from it. An unanchored tree has one fewer edge than vertices.

The limiting graph is indexed by x modulo P. With u=−p⁻¹ mod P and interval length c in normalized units, an anchor or edge start of type z is present if (x−uz) mod P < c. A switch of raw length s joins x to x+us. A subtlety absent from the single-displacement path model: a limiting cycle can wind around the circle, in which case it need not close on the finite wheel. Keep a signed integer potential using the **raw lengths** 6 and 10 on a spanning tree. A non-tree edge with equal potentials after adding its signed length produces an exactly closing cycle. One nonzero raw circulation is not used as a sufficient certificate.

## Exact integer thresholds

For each of the 48 unit classes, at the threshold c every component has an anchor or a zero-raw-circulation fundamental cycle. At c−1 there is an unanchored tree. The integer table is

    c:      21 22 23 24 25 28 30 34 36 38 44 46 48 50 52 82
    count:  4 6 2 2 2 4 2 4 2 4 2 2 6 2 2 2

The certificates persist on the finite p-wheel and give the threshold cp/156+O(1) in the number of periods. More explicitly, after multiplication by P inverse, starts and shifts differ from their ideal scaled positions by bounded offsets in original wheel units. Each at-threshold spanning path has bounded length, so one common shift of O(1) followed by lengthening all intervals by twice that amount retains any required incidence. A zero-raw-sum cycle closes exactly and distinct ideal vertices stay distinct. For the lower bound select the bad unit cell at c−1 and, at the ideal length c−η, the final portion of that cell, of length η. Throughout its translated copies the memberships are those at c−1. Taking η=C/p with C sufficiently large puts a finite point away from all endpoint errors in the bad finite tree and away from the two terminal anchors. The entire tree then lifts unchanged, including missing incidences. Both arguments are for fixed P; thresholds do not require uniformity as templates grow.

Consequently, with n periods and 3n selectors, the least scaling factor must include primes of each unit class below 156n/c+O(1), and including those primes suffices up to the fixed divisors of P. Apply the prime number theorem in fixed progressions to get (1/144) Σ_u 156/c(u). Actual consecutive-prime realization still needs the prime-tuple conjecture with the usual extra composite-site CRT constraints. The leading prime-2 wall is not addressed.

## Replay

```js
function wheelmask(P,A,E,c,u){
const mod=x=>(x%P+P)%P;let anchor=Array.from({length:P},(_,x)=>A.some(a=>mod(x-u*a)<c)),adj=Array.from({length:P},()=>[]),i=0;
for(const [a,s] of E)for(let x=0;x<P;x++)if(mod(x-u*a)<c){let y=mod(x+u*s);adj[x].push([y,s,i]);adj[y].push([x,-s,i]);i++;}
let seen=new Map(),fail=0,winding=0;for(let x=0;x<P;x++)if(!seen.has(x)){const q=[x], edges=new Set();seen.set(x,0);let anc=false,zero=false,wind=false;for(let j=0;j<q.length;j++){let y=q[j],d=seen.get(y);anc||=anchor[y];for(let [z,s,e] of adj[y]){if(edges.has(e))continue;edges.add(e);if(!seen.has(z)){seen.set(z,d+s);q.push(z)}else if(seen.get(z)===d+s)zero=true;else wind=true;}}if(!anc&&!zero){if(wind)winding++;else fail++;}}return {fail,winding};
}
const gcd=(a,b)=>b?gcd(b,a%b):a, P=156;
const A=[0,4,14,22,32,48,58,66,76,80,94,142], E=[[15,6],[59,6],[113,10]];
const H={};
for(let u=1;u<P;u++)if(gcd(u,P)===1){
 let c=0; while(wheelmask(P,A,E,c,u).fail)c++;
 const r=wheelmask(P,A,E,c,u);
 if(r.fail || r.winding || !wheelmask(P,A,E,c-1,u).fail)throw Error(u);
 H[c]=(H[c]??0)+1;
}
console.log(H);
```

Archive mechanisms: the [June CRT quotient](https://github.com/eliottcassidy2000/math/blob/9810b243204af4b8a1d4a65e36d3008ba8135bee/07-reflections/lrc-n14-metagraph-crt-proof-s524.md) separates local gates; [authenticated fibres](https://github.com/eliottcassidy2000/math/blob/36eae186900685d75c1b21c78b041ee1a1fa74f0/05-knowledge/results/sixslot570_20261024/FIBRES.md) separate named switches from quotient choices; the [wired tensor cycle audit](https://github.com/eliottcassidy2000/math/commit/330c78fad82890eb3f2026e0e567236eaae27b73) distinguishes a formal cyclic support from compatible simultaneous lifts.
