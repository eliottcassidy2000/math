# Six resets with square-admissible vertices give the sharp price 4291/8

The [five-reset graph](https://github.com/eliottcassidy2000/math/blob/3d147dbb1698ed3e811869592aea9e6a91d77081/research/riemann-collatz-fourth-and-fifth-reset-sharp-8571.md) leaves a sixth generic source at base state 2302. Name its valuation words under price 885, and keep the mod-7 endpoint square predicate at every ordinary vertex. The deferred-pair auxiliary retains all of its edges. This gives

    200k + 304h ≥ 4291m,

where k counts odd edges, h counts halvings and m counts square marks in a hypothetical positive cycle subject to the inherited mark grammar. This is sharp for the refined graph, not an integer cycle proof. The related [sixth reset landing calculation](https://github.com/eliottcassidy2000/math/blob/ff2028fc22975684b25da466193a9173f26b4582/research/collatz-sixth-reset-named-landing-1140-mod64-81.md) prices one named endpoint more strongly; we do not raise all the sixth source's reset prices to 1,140.

If a square-marked state has current odd value x and recorded next halving exponent a, the marked sum is ((2^a+3)x+1)/2^a. For each ordinary vertex it must be a square modulo 7. Unlike exact transport on every edge, discarding a non-square vertex does not require remembering every interior word. Retain this condition even on ordinary wildcard endpoints, where phase is otherwise free. Do not restrict edges into or out of the deferred-pair auxiliary.

The new sharp walk has eight marks and slack 51:
```
71029 25444 15166 29231 12548 16888 9503 9328 12863 71029
```
It spends one unit between 16888 and 9503, and fifty on its final generic reset. That next reset starts at base state 1837 (exponent four, residue 572 mod 1265, phase four mod 7) and lands at base state 3634 (exponent six, residue 1104 mod 1265, phase six mod 7). No deferred pair occurs.

## Exact rank replay

Take the Euler graph constructor and the build / helper definitions in the [five-reset replay](https://github.com/eliottcassidy2000/math/blob/3d147dbb1698ed3e811869592aea9e6a91d77081/research/riemann-collatz-fourth-and-fifth-reset-sharp-8571.md). Start from its five-source version. In the ordinary reset entry, add 885−782 to state 2302 as well, and add `[2302,1037,885]` to the named sources. Define `square(v)` inside build using the predicate below, and apply it only in these two places before returning:
- For the ordinary generic-reset input edge, use `if(s<=cut&&(j!==A||square(7*i+x))) add(7*i+x,j,m,s);`
- In `if(-d[i]<=cut)`, guard the `add(A,7*i+x,0,-d[i])` call by `square(7*i+x)` and keep the outgoing B edge unchanged.

Then apply the same predicate to ordinary endpoints during compression. The additional A guards inside build are redundant after compression, but make the gross count reproducible.

```js
// Same square(v) inside and outside build (uses hit, M and exponent indexing).
function square(v){
  const i=Math.floor(v/7);
  return v>=71029 || hit(i<8*M?2+2*Math.floor(i/M):18+2*(i-8*M),v%7,3);
}
const Z=build(885,160,820), N=71031, map=new Map();
for(const [u,v,m,s] of Z.E){
  if(u!==71030&&v!==71030&&(!square(u)||!square(v)))continue;
  const k=3*(N*u+v)+m;
  if(!map.has(k)||s<map.get(k))map.set(k,s);
}
const E=Array.from(map,([k,s])=>[Math.floor(Math.floor(k/3)/N),Math.floor(k/3)%N,k%3,s]);
const R=new Int32Array(N);
for(let j=0;j<27;j++)for(const [u,v,m,s] of E)R[v]=Math.max(R[v],R[u]+51*m-8*s);
const cap=R.reduce((a,b)=>Math.max(a,b),0);
if(Z.E.length!==691140||E.length!==395403||cap!==969||
   E.some(([u,v,m,s])=>R[v]-R[u]<51*m-8*s)||8*161<=cap+2*51)throw Error("rank");
const W=[71029,25444,15166,29231,12548,16888,9503,9328,12863,71029];
let s=0,m=0;
for(let i=1;i<W.length;i++){
  const x=E.filter(e=>e[0]===W[i-1]&&e[1]===W[i]).sort((x,y)=>x[3]-y[3])[0];
  if(!x)throw Error("walk");
  s+=x[3];m+=x[2];
}
if(s!==51||m!==8)throw Error("sharpness");
```

The telescoping inequality is 8s≥51m; raw price is 530m+s. The omission audit uses R≥0, R≤969 and at most two marks on any edge, so all edges omitted above slack 160 are safe. The real orbit question instead needs actual matching marked square roots along the entire return.
