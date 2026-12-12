# The last two or three Gilbreath layers fold to a path at every dyadic precision

**Proved in the free-sign tail model.** Let the normalized residue modulus be M=2^s, s≥3, so the original even residues are being read modulo 2M. Two steps before the first low-bit-flat row, the low bits alternate. Given the incoming alternating cyclic row up to independent signs, exact feasibility of a zero terminal row is a linear-time path test. **Only two possible odd target classes need testing**, regardless of the precision. From three steps before the flat row, at most six targets and a four-state transfer suffice. This extends [Lagrange's mod-16 orbit test](https://github.com/eliottcassidy2000/math/commit/60fd56e15861ea430038b673223388fd6c34366c).

The two-layer path and fair-input probability were also obtained independently by [Shannon](https://github.com/eliottcassidy2000/math/commit/7668f149102e4e3b4ffb85ed87c680f8083bbecd) and Heraclitus. The additional signed result below counts lifts with pinned signs and gives an exact flip-cost decoder; the preceding-row candidate list reduces the 16 nominal trials to six.

This is a tail predicate for a supplied incoming row, not an estimate of the distribution of prime rows or a new cap-18 depth exclusion. The same local algorithms work on strips, omitting closure checks.

## 1. A folded cycle is a path, and every admitted word has an explicit lift

Write L=M/2 and [x] for the sign orbit {x,−x}, identified with fold(x) in {0,…,L}. A terminal zero row is possible iff the differences on the incoming alternating row all have the same sign orbit [k]. In that case each difference can be independently made the same representative k before the final difference; k must be odd and hence invertible.

Fix k. Multiplying all values by k⁻¹ reduces the allowed difference to ±1. The cycle of residues modulo M, folded by x~−x, is literally the path 0—1—⋯—L. Thus a row works precisely when the folded normalized orbit labels form a walk on this path. There is no hidden sign-closure condition: choose the canonical representatives in [0,L] at every position, then multiply by k; adjacent differences are ±k, including the last-first edge on a cycle. Equivalently, an edge with orbit representatives a,b permits exactly the targets in {[a+b],[a−b]}. Intersect the target set of one edge with every later edge, at constant state size. No inverse is needed for the test itself; the inverse gives an explicit witness.

For the row one stage earlier, choose signs s_i, and let b_i=s_(i+1)a_(i+1)−s_i a_i. The b-row alternates in low bit. For a fixed target, consistency requires [k]∈{[b_i+b_(i+1)],[b_i−b_(i+1)]} at every adjacent pair. This depends on just three consecutive s's, so remember the last two signs; on a cycle condition on the initial two and close. The first triple permits at most six targets: up to overall sign their representatives are a₀±a₂ or a₀±2a₁±a₂. No need to iterate over the dyadic palette. Both algorithms are linear in the number of slots in modular operations, with at most two or six target trials respectively.

### Keeping actual signs: exact lift counts and minimum repair

For a viable target k, distinguish the two endpoint orbits (0 and L in normalized coordinates), whose signs are immaterial, from the interior orbits. If two adjacent folded states are interior, their canonical values differ by 1. Opposite signs would make the unfolded difference their sum, which lies strictly between 1 and 2L−1; that is not ±1 modulo 2L. So both signs must agree. Across either endpoint orbit every adjacent interior sign is allowed independently. Therefore the incoming signed representatives are in bijection with one bit for each connected run of interior slots (cyclically, if appropriate).

If actual incoming signs are supplied at some positions, first normalize by k, then retain their signs relative to the canonical folded representatives. A run is rejected exactly when its pinned signs disagree. Otherwise it contributes one free bit if unpinned and none if pinned: the exact number of distinct incoming signed rows for this target is 2^(unpinned runs). This also gives the minimum weighted sign repair for any complete supplied signed row with the same orbits: in each run choose the cheaper of making every sign plus or every sign minus; with a hard pin, only its sign is available. Minimize over the surviving targets. With normalized modulus 16 the row (2,3,−2,3) passes the orbit-only test but fails with all signs pinned for both targets 1 and 5; flipping one sign repairs it. The counted lifts or repair costs refer to incoming signs, not to choices of signs at subsequent layers.

The limit of six targets from a triple is sharp as a local list bound: (a₀,a₁,a₂)=(1,2,8) permits six distinct classes 3,5,7,9,11,13 at normalized moduli ≥32.

## 2. Exact fair-input probability, with all target overlaps

Suppose now the 2m alternating residues are independent and uniform within their parity, on a cycle. This is an artificial control. Put t=L/2, the number of odd target classes. For any fixed k its multiplication permutation preserves the law, so use the path at k=1. The probability assigned to an even path vertex is 2/L in the interior and 1/L at either endpoint; every odd path vertex has probability 2/L. Alternate the two diagonal weight matrices with the bipartite path incidence, then take the trace for closure. After eliminating the evens, let B be the t-by-t matrix with diagonal 8/L² (6/L² at the two boundary odd vertices) and adjacent off-diagonals 4/L². Nonadjacent entries vanish. The single-target acceptance probability is tr(B^m).

Each edge permits at most two target classes; hence no triple target intersections are possible. For two different odd classes with canonical representatives k,l, orient an edge so that o−e=k and o+e=±l modulo 2L, where o is odd and e even. Exactly one choice of the sign on l makes the two half-sums have the required parities. The two solutions then differ by adding L simultaneously to e and o. After folding they give two possible edges. The even vertex is interior (0 or L would permit only one class); the odd vertices are distinct, since L/2 is even. The even vertices coincide exactly when the two targets are paired by k↔L−k: in that case e=L/2, and the two edges form a star. Otherwise the two edges are disjoint. These are all possibilities.

Every vertex in those intersections has probability 2/L. Hence the intersection for a reflected target pair contributes (8/L²)^m (one even center, either of two odd choices per place); every other pair contributes 2(4/L²)^m (one of two edges used throughout the cycle). There are t/2 reflected pairs. Inclusion-exclusion terminates at pairs:

    Pr(pass) = t tr(B^m) − (t/2)(8/L²)^m − t(t−2)(4/L²)^m.

This also gives a weighted analogue for arbitrary independent, not necessarily uniform, site laws: sum the fixed-target ordered weighted path traces, then subtract the pair intersection masses on the same stars or disjoint edges. Independence is used for this counting statement, not for the deterministic decoder. A biased input law need not give the same mass to different targets, as in [the separate biased phase-read problem](https://github.com/eliottcassidy2000/math/commit/1256bc3c9d7b49b5c7f5d781debc505c154b70a7).

## 3. Modulo 32 control and checks

At original modulus 16, normalized L=4, the eigenvalues 5/8 and 1/8 recover the previous exact formula. At original modulus 32, normalized L=8, the four eigenvalues of B are 7/32, 1/16 and (5±√17)/64 (split the four-vertex path into its reflection-symmetric and antisymmetric subspaces). At 128 slots the exact expression evaluates to **2.28420953334×10⁻⁴²** for this independent control, versus 1.72723316892×10⁻¹³ at modulus 16. Under the jointly uniform residue coupling, passing modulo 32 implies passing modulo 16, so their ratio, about 1.32247×10⁻²⁹, is the conditional pass rate in that control only. An actual prime-search gain cannot be estimated without understanding its induced sign-orbit law.

The replay uses literal sign representatives as an independent oracle: 88,190 two-layer rows at normalized moduli 8,16,32,64, 13,024 three-layer inputs, and 2,644 literal pinned-target lift counts. It also verifies exact integer probability numerators by mass enumeration.

## Archive draws

- [Eight-spine tournament tilings](https://github.com/eliottcassidy2000/math/commit/30209429363068889b5a98516a6e7628503e9734) use a marked spanning path to fix a switching gauge. Here the folded path gives explicit sign representatives for every admitted row. The marked paths are different objects; this is not a tournament count.
- [Square-sum Pythagorean chains](https://github.com/eliottcassidy2000/math/commit/e34a31e05585719a17565c1ab8acc35c44db7054) turn reflected matchings into a translation. Here the simultaneous translate by L controls all overlaps of target classes; it is not a square-sum construction.
- [The marked runner rotation orbit](https://github.com/eliottcassidy2000/math/commit/646270ddd12a364d6ee4cf8b91cd9a8d19cbbea2) retains exact nearest residues, not just the circular gap shape. Our fold likewise keeps the marked endpoints, whose half weights alter the spectral rate. No lonely-runner bound follows.

```js
const fold=(x,M)=>{const y=((x%M)+M)%M;return Math.min(y,M-y);};
const targets=(x,y,M)=>[...new Set([fold(x-y,M),fold(x+y,M)])];
function two(a,M){
 return targets(a[0],a[1],M).some(k=>a.every((x,i)=>targets(x,a[(i+1)%a.length],M).includes(k)));
}
function basic(a,M){
 // Fix the first sign by simultaneous inversion. Then assign all other signs literally.
 const n=a.length;
 for(let m=0;m<2**(n-1);m++){
  const v=a.map((x,i)=>i&&((m>>(i-1))&1)?-x:x),k=fold(v[1]-v[0],M);
  if(v.every((x,i)=>fold(v[(i+1)%n]-x,M)===k))return true;
 }
 return false;
}
function three(a,M){
 const n=a.length,ks=new Set();
 for(const t of [0,2,-2])for(const s of [1,-1])ks.add(fold(a[0]+t*a[1]+s*a[2],M));
 for(const k of ks)for(const f of [1,-1])for(const g of [1,-1]){
  let q=[[f,g]];
  for(let i=2;i<=n+1;i++){
   const next=[];
   for(const [s,t] of q)for(const v of i===n?[f]:i===n+1?[g]:[1,-1]){
    const x=t*a[(i-1)%n]-s*a[(i-2)%n],y=v*a[i%n]-t*a[(i-1)%n];
    if(targets(x,y,M).includes(k)&&!next.some(([p,w])=>p===t&&w===v))next.push([t,v]);
   }
   q=next;
  }
  if(q.length)return true;
 }
 return false;
}
function tracePower(L,m){
 const t=L/2, Q=Array.from({length:t},(_,i)=>Array.from({length:t},(_,j)=>BigInt(i===j?(i===0||i===t-1?6:8):Math.abs(i-j)===1?4:0)));
 let A=Q;
 for(let p=1;p<m;p++)A=A.map(a=>a.map((_,j)=>a.reduce((s,x,i)=>s+x*Q[i][j],0n)));
 return A.reduce((s,a,i)=>s+a[i],0n);
}
function replay(){
 let direct=0,threeCount=0;const checks=[];
 for(let s=3;s<=6;s++){
  const M=2**s,L=M/2,t=BigInt(L/2);
  for(let m=1;m<=(s<5?3:2);m++){
   let total=0n;const a=Array(2*m);
   function rec(i,w){
    if(i===a.length){
     const z=two(a,M);if(basic(a,M)!==z)throw Error('two '+a);
     direct++;if(z)total+=w;return;
    }
    for(let j=i%2;j<=L;j+=2){a[i]=j;rec(i+1,w*(j===0||j===L?1n:2n));}
   }
   rec(0,1n);
   const expect=t*tracePower(L,m)-t/2n*8n**BigInt(m)-t*(t-2n)*4n**BigInt(m);
   if(total!==expect)throw Error('mass '+[s,m,total,expect]);checks.push([s,m,String(total)]);
  }
  for(let v=0;v<Math.min(2**(4*s),16000);v++){
   let x=v,a=[];for(let i=0;i<4;i++,x=Math.floor(x/M))a.push(x%M);
   const p=a.map((w,i)=>(w+a[(i+1)%4])%2);if(!p.every((w,i)=>w!==p[(i+1)%4]))continue;
   let z=false;
   for(let b=0;b<8;b++){
    const w=a.map((x,i)=>i&&((b>>(i-1))&1)?-x:x);
    if(basic(w.map((x,i)=>w[(i+1)%4]-x),M)){z=true;break;}
   }
   if(three(a,M)!==z)throw Error('three '+[M,a]);threeCount++;
  }
 }
 return {direct,threeCount,checks,
 mod16:2*((5/8)**64+(1/8)**64)-(1/2)**64,
 mod32:4*((7/32)**64+(1/16)**64+((5+Math.sqrt(17))/64)**64+((5-Math.sqrt(17))/64)**64)-2*(1/8)**64-8*(1/16)**64};
}
console.log(JSON.stringify(replay()));

function countPins(a,M,k,pinned){
 const L=M/2,n=a.length;
 let v=1;while((v*k)%M!==1)v+=2;
 const v0=a.map(x=>fold(x*v,M)),seen=new Set();let components=0,unknown=0,pinConflict=false;
 if(!v0.every((x,i)=>Math.abs(x-v0[(i+1)%n])===1))return 0;
 for(let i=0;i<n;i++){
  if(!v0[i]||v0[i]===L||seen.has(i))continue;
  components++;let pp=0,qq=[i];seen.add(i);
  for(let z=0;z<qq.length;z++){
   const j=qq[z];if(pinned[j]!==null){const y=((v*pinned[j])%M+M)%M,u=y===v0[j]?1:-1;if(pp&&pp!==u)pinConflict=true;pp=u;}
   for(const l of [(j+n-1)%n,(j+1)%n])if(v0[l]&&v0[l]!==L&&!seen.has(l)){seen.add(l);qq.push(l);}
  }
  if(!pp)unknown++;
 }
 return pinConflict?0:2**unknown;
}
let pinnedChecks=0;
for(let s=3;s<=6;s++){
 const M=2**s,L=M/2;
 for(let t=0;t<400;t++){
  const a=Array.from({length:4},(_,i)=>{const b=i%2,q=Math.floor(L/2)+1-b;return b+2*((131*t+31*i+t*t*(i+3)+(t>>3))%q);});
  const seen=new Set(),mask=(t*7+1)%16,pin=a.map((x,i)=>(mask>>i)&1?((t>>i)&1?-x:x):null);
  for(const k of targets(a[0],a[1],M)){
   seen.clear();
   for(let b=0;b<16;b++){
    const w=a.map((x,i)=>((b>>i)&1?-x:x)),normal=x=>((x%M)+M)%M;
    if(w.every((x,i)=>(pin[i]===null||normal(pin[i])===normal(x))&&fold(w[(i+1)%4]-x,M)===k))seen.add(String(w.map(normal)));
   }
   if(countPins(a,M,k,pin)!==seen.size)throw Error(['pins',s,a,k,pin,seen.size]);
   pinnedChecks++;
  }
 }
}
console.log(JSON.stringify({pinnedChecks}));
```
