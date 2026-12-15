# A sign-free terminal residue fiber stays one progression

A fixed initial prime prefix and the complete modular chart of the terminal diagonal leave an exact, simple set of possible wall heights, without keeping any comparison signs, including ties. This strengthens the [bounded terminal interval algorithm](https://github.com/eliottcassidy2000/math/blob/main/research/gilbreath_bounded_last_gap_residue_intervals_and_cramer_scale_scan_20261214.md) in the full-modulus case, and complements the [two-residue reset certificate](https://github.com/eliottcassidy2000/each-problem/blob/2b42b5070c460b91b98c8aa8d19527a531d91a4d/gilbreath/two-ternary-reads-lock-the-terminal-suffix.md) and [tie-erased sign result](https://github.com/eliottcassidy2000/math/blob/a81d319fda627610048db8a9ab4e987ba2bbaf49/research/gilbreath_terminal_radius_erasing_all_ties_20261215.md).

## Exact one-interval theorem

Let L be a positive integer. Let the initial possible terminal values form one interval in a progression of step L, possibly unbounded above. At each fold the left driver d is fixed because all earlier labels are fixed. Apply x→|x−d| and retain only the prescribed residue of the result modulo L. Then **every reachable height set remains a single interval in a progression of step L**, or is empty.

Indeed the lower and upper sides of d map to intervals in residue classes d−a and a−d respectively, where a is the input residue. If they are distinct, at most one side survives the next residue. If both survive, d−a≡a−d mod L. In that case the two nearest allowable points on opposite sides of d either coincide at d, or are equally distant L/2 from it (if d is a lattice point but the split excludes its duplicate, the images start one step apart). So the image intervals merge. If one side was empty there is nothing to merge. Endpoints alone suffice at every stage. This gives a linear-time exact diagonal update, with no bound needed on the terminal value and no search through sign patterns. A chosen final height can be witnessed by backtracking using d±height in the preceding intervals.

For the prime-prefix test, take L=lcm(2,M). Fix the terminal label's residue mod M and its odd parity; admit every such integer larger than the previous prime, whether composite or prime. Parity of every changed cell is already fixed by parity of its parents, since absolute difference equals addition mod 2. Thus the mod-M chart and the arithmetic parity information prescribe a full mod-L residue at every affected cell. The single-interval theorem applies exactly. A singleton determines the apex even if the terminal label itself is not determined.

## Consecutive-prime replay

Across endpoints p_2,...,p_4096 starting at p_0=2, with p_4096=38891:

| Chart modulus | Singleton apex fiber | Unbounded apex fiber | Finite fiber with multiple values |
|--|--:|--:|--:|
| 3 | 4093 | 2 | 0 |
| 4 | 2085 | 2010 | 0 |
| 5 | 4093 | 2 | 0 |
| 7 | 4093 | 2 | 0 |

The only unbounded fibers for moduli 3,5,7 are the endpoints 5 and 11. For instance, without **any** sign data, the full mod-3 right diagonal excludes every wrong apex for each tested endpoint after 11, even allowing composite replacements. In contrast the mod-4 chart has a much larger blind set. This is not an algorithm that derives the observed chart from an unknown prime tape, or a theorem that the genuine next prime supplies the needed chart. It does not prove Gilbreath. A useful next step is to prove that a bounded-width interval is entered on the actual arithmetic tape without presupposing its right diagonal.

The [ternary flag atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/45f4efab7e21df0e959e0a4db9e267fc65db8c85/abstract-concepts/ternary-fold-joint-zero-pin-closure.md) explains why forgetting the nonzero residue label loses this exact local update. The [sharp pinned-wall strip](https://github.com/eliottcassidy2000/math/blob/c69529d7fe7a62d5381bc6e1a24a994634d3402c/research/gilbreath_any_modulus_pinned_strip_sharp_positive_gap_alias.md) makes a different assumption: a known wall of ones with multiple movable top labels. The present result needs only a fixed top prefix and reads the still-unknown apex from the chart. Compare the [published original conjecture and computation by Odlyzko](https://www-users.cse.umn.edu/~odlyzko/doc/arch/gilbreath.conj.pdf); this audit is about information in a modular read, not an extension of the unconditional computation.

## Replay

The triangle scan reuses endpoint intervals from each right parent. Then 12,000 local checks compare against direct enumeration.
```js
function scan(M,N){
const L=M%2?2*M:M, ps=[], max=130000; const bad=new Uint8Array(max);
for(let i=2;i<max;i++)if(!bad[i]){ps.push(i);for(let j=i*i;j<max;j+=i)bad[j]=1}
const A=Float64Array.from(ps.slice(0,N+1)), lo=Float64Array.from(A), hi=new Float64Array(N+1).fill(Infinity);
const mod=x=>(x%L+L)%L; for(let j=1;j<=N;j++)lo[j]=ps[j-1]+1+mod(ps[j]-ps[j-1]-1); const stat={single:0,open:0,finiteMany:0,examples:[]};
for(let t=1;t<=N;t++){
 for(let j=0;j<=N-t;j++){
  const d=A[j], r=Math.abs(A[j+1]-d), a=lo[j+1],b=hi[j+1]; A[j]=r;
  let z=Infinity,w=-Infinity;
  if(a<=d&&mod(d-a-r)===0){const v=Math.min(b,a+L*Math.floor((d-a)/L));z=d-v;w=d-a}
  if(b>=d&&mod(a-d-r)===0){const u=Math.max(a,a+L*Math.ceil((d-a)/L));z=Math.min(z,u-d);w=Math.max(w,b-d)}
  if(!Number.isFinite(z)||w<z)throw Error("lost actual");
  lo[j]=z;hi[j]=w;
 }
 if(t<2)continue;
 if(lo[0]===hi[0])stat.single++;else{stat[hi[0]===Infinity?"open":"finiteMany"]++;if(stat.examples.length<16)stat.examples.push([t,ps[t],lo[0],hi[0]])}
}
return {M,last:ps[N],...stat}
}
console.log([3,4,5,7].map(m=>scan(m,4096)));
let seed=6185;
const rand=n=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed%n};
for(let k=0;k<12000;k++){
 const L=1+rand(24),a=rand(80),b=a+L*rand(32),d=rand(360),r=rand(L);
 let lo=Infinity,hi=-Infinity;const mod=x=>(x%L+L)%L;
 if(a<=d&&mod(d-a-r)===0){let v=Math.min(b,a+L*Math.floor((d-a)/L));lo=d-v;hi=d-a}
 if(b>=d&&mod(a-d-r)===0){let u=Math.max(a,a+L*Math.ceil((d-a)/L));lo=Math.min(lo,u-d);hi=Math.max(hi,b-d)}
 const actual=new Set();for(let x=a;x<=b;x+=L){const y=Math.abs(x-d);if(y%L===r)actual.add(y);}
 const fromIntervals=new Set();for(let y=lo;y<=hi;y+=L)fromIntervals.add(y);
 if(actual.size!==fromIntervals.size||[...actual].some(y=>!fromIntervals.has(y)))throw Error(JSON.stringify({L,a,b,d,r}));
}
console.log("12,000 local exhaustive comparisons matched.");
```
