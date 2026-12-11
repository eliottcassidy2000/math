# Exact product covers for reversal palettes, with rank-four rigidity

This is the fixed-coordinate question, not the separate [p-state edit and deletion spectrum](https://github.com/eliottcassidy2000/math/commit/dcb2eedecf4e423f180275872efeeeb1f747a842). Each of the M=binom(n,2) unordered pairs has a palette of size p and an involution giving the change of state when the reference direction reverses. Let f be the number of fixed colors and r=(p−f)/2 the number of opposing-color pairs. A product chart allows an arbitrary nonempty set at every coordinate. It must meet every isomorphism class, where vertex permutations relabel the pairs with the indicated direction convention.

Let u(n) be the maximum number of ordinary binary directions that one universally realizable partial orientation can prescribe. Then the **minimum number of labeled boards** in a universal product chart is exactly

    p^(M−u(n)) (p−r)^u(n).

This transfers the binary result, with no restriction that p be prime. For p=3 with one neutral color, n=4 gives 144 boards meeting 42 classes, and the [binary seven-free-arc result at n=6](https://github.com/eliottcassidy2000/math/commit/e7d50b500326f5f55d41c962bc9b5d6a7448925a) gives 559,872 boards. The original binary parameter is the unavoidable directed-subgraph size of [Linial, Saks and Sós](https://real.mtak.hu/110560/1/Linial1983_Article_LargestDigraphsCoNtaiNedINAllN.pdf), so u(n)=n log₂ n+O(n log log n).

## The product bound is exact

Each fixed color must occur in every coordinate: test the all-one-color board. Each opposing pair must have at least one of its directions available at each coordinate, by testing boards with just that reversal orbit. For a given opposing pair, the coordinates where it loses one direction form a universally realizable binary prescription, so at most u(n) such losses are possible. Let d_e be the number of omitted colors at pair coordinate e. Then 0≤d_e≤r and Σ_e d_e≤r u(n). For r>0 the chord inequality of log(p−d) gives

    log(p−d_e) ≥ log p − (d_e/r) log(p/(p−r)).

Summing proves the lower bound. For attainment, use one optimal binary pinned pattern and retain on each pinned edge all fixed colors and the direction agreeing with the pattern from each opposing pair. Every palette board can be collapsed to a binary orientation (choose either direction at fixed-color edges). A relabeling that makes the binary pattern fit also makes the palette board fit. If r=0, the all-one-color tests force the full product.

Equality when r>0 forces d_e∈{0,r} and exactly u(n) restricted coordinates. The **locations** of omissions align at every optimum. Their **directions** need not follow from concavity alone. Quantitatively, if a chart costs at most exp(η) times the optimum, strong concavity gives

    [(ru−Σ d_e)/r] log(p/(p−r)) + Σ_e d_e(r−d_e)/(2p²) ≤ η.

Indeed the second derivative of log(p−d) is at most −1/p² on the interval. This prices both missing omissions and partly restricted edges.

## In ranks three and four the directions must align too

At n=3 an optimal two-edge binary prescription is a directed path; the only two admissible templates on a given pair of pinned edges are opposite. At n=4 the binary optimum is four pins: five pins would leave just two boards, fewer than the four binary classes. The only universal four-edge orientation, up to relabeling and reversal, uses a four-cycle with three arrows cyclically aligned and the fourth reversed. In coordinates 01,02,03,12,13,23, write four pins on 02,03,12,13 as (1,0,0,0) with 1 denoting a reversed reference edge. Varying the two other bits gives all four binary score multisets.

To see uniqueness, the other possible underlying graph is a triangle with a pendant edge. The pinned triangle must be transitive. In the source-plus-three-cycle and sink-plus-three-cycle tournaments, its three vertices must include the source or sink respectively, and the pendant vertex is the unused cycle vertex. For each of top, middle, or bottom as the attachment, the two hosts require opposite directions of the pendant edge, using the oriented cycle on the other three vertices. Thus that support fails. On the four-cycle, a directed cycle fails in a transitive host. If two edges point each way around the cycle, they are either alternating or consecutive in pairs; both patterns fail in the source-plus-cycle host. In the alternating case the second pinned source would have to beat two cycle vertices. In the consecutive case the pinned sink would have to be beaten by two cycle vertices. The actual source must map to a pinned source because all other pinned vertices have incoming edges.

Two opposing palette pairs cannot choose different exceptional edges on the common four-cycle. The exact two-pair replay below tests all 3,840 aligned-location prescriptions at n=4 and finds 48 universal ones. They are precisely the 12 choices of support plus exceptional edge, times the four whole-orbit sign choices. This already proves the rigidity for any p: restrict to any two opposing-color orbits to force their exceptional edges to agree. Thus at n=4 all optimizers are binary lifts up to a separate global reversal in each palette orbit, with 12·2^r labeled choices for r>0. The replay also independently checks one fixed color. This directional rigidity is not claimed at larger n.

## A separate cycle-support benchmark

Fix an undirected cycle C_m as the nonneutral support of a neutral ternary board, with all other pairs neutral. Its symmetries are rotations and reflections, with reflection reversing all cyclic signs. All pins of a universal oriented chart must have the same cyclic sign because the uniformly cyclic class has to be represented.

Two pins at cyclic separation d work precisely when m/gcd(m,d) is odd: the step-d graph is a union of cycles, and any two-coloring must have an agreeing edge exactly when one of those cycles is odd. An agreeing negative edge is made positive by reflection, then rotation matches the pins. Thus power-of-two lengths have capacity one, while any other length has a two-pin chart.

For the five Fermat prime lengths 3,5,17,257,65537 the capacity is exactly two. The supplementary replay shows why no three pins work there. For prime m set h=(m−1)/2 and normalize any triple by translating and dilating to {0,1,k}. A unit dilation preserves the action by rotations and sign-reversing reflections. If there is t from 1 to h with h<(kt mod m)≤h+t, the dilated triple has all three consecutive circular gaps at most h. Thus it and its reflection cannot fit in h+1 consecutive positions, because containment there would require a gap at least m−h=h+1. Color an interval of h positions positive and its complement negative, then pull back the dilation. This avoids both possible signs of the pinned triple. The gap replay succeeds on all five lengths, and on all primes through 3001 except the two equivalent normalized cases at 7. Those cases at 7 also fail by a direct finite coloring check. No all-prime theorem or characterization of Fermat primes is asserted.

## Exact two-pair rigidity replay

```js
function analyze(n,p,u){
 const rev=x=>x===4?4:x^1, edges=[];
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)edges.push([i,j]);
 const M=edges.length,P=Array.from({length:M},(_,i)=>p**i);
 const all=n=>n===0?[[]]:all(n-1).flatMap(x=>Array.from({length:n},(_,i)=>[...x.slice(0,i),n-1,...x.slice(i)]));
 const perms=all(n), map=perms.map(t=>edges.map(([i,j])=>{
  const a=t[i],b=t[j];return [edges.findIndex(([x,y])=>x===Math.min(a,b)&&y===Math.max(a,b)),a>b];
 }));
 const count=Array(p**M).fill(-1);let C=0;
 for(let b=0;b<count.length;b++)if(count[b]<0){
  const x=P.map(v=>Math.floor(b/v)%p);
  for(const T of map){let y=0;for(let i=0;i<M;i++)y+=P[i]*(T[i][1]?rev(x[T[i][0]]):x[T[i][0]]);count[y]=C;}
  C++;
 }
 const configs=[], stats={},types={};
 const bit=x=>{let s=0;for(;x;x&=x-1)s++;return s;};
 for(let mask=0;mask<1<<M;mask++)if(bit(mask)===u){
  const loc=Array.from({length:M},(_,i)=>i).filter(i=>(mask>>i)&1);
  for(let a=0;a<1<<u;a++)for(let b=0;b<1<<u;b++){
   const allowed=Array.from({length:M},(_,i)=>Array.from({length:p},(_,j)=>j));
   for(let j=0;j<u;j++)allowed[loc[j]]=[a>>j&1,2+(b>>j&1),...(p===5?[4]:[])];
   const seen=new Uint8Array(C);let s=0;
   function visit(i,y){if(i===M){if(!seen[count[y]]){seen[count[y]]=1;s++;}return;}for(const v of allowed[i])visit(i+1,y+v*P[i]);}
   visit(0,0);if(s!==C)continue;
   const diff=bit(a^b),d=Math.min(diff,u-diff);stats[d]=(stats[d]||0)+1;
   const q=[mask,a,b];configs.push(q);
  }
 }
 function make(mask,a,b){let j=0,x=Array(M).fill(-1),y=x.slice();for(let i=0;i<M;i++)if(mask>>i&1){x[i]=a>>j&1;y[i]=b>>j&1;j++;}return [x,y];}
 function encode(T,A,B,flipA,flipB,swap){
  let m=0,a=0,b=0,k=0;
  for(let i=0;i<M;i++){let [j,f]=T[i];if(A[j]<0)continue;
   m|=1<<i;
   a|=((swap?B[j]:A[j])^Number(f)^flipA)<<k;
   b|=((swap?A[j]:B[j])^Number(f)^flipB)<<k;k++;
  }return (m<<2*u)+(a<<u)+b;
 }
 const orbits=new Map();
 for(const [m,a,b] of configs){
  const [A,B]=make(m,a,b);
  let key=Infinity;
  for(const T of map)for(let x=0;x<2;x++)for(let y=0;y<2;y++)for(let sw=0;sw<2;sw++)key=Math.min(key,encode(T,A,B,x,y,sw));
  if(!orbits.has(key))orbits.set(key,[m,a,b,0]);
  orbits.get(key)[3]++;
 }
 return {n,p,C,stats,orbits:[...orbits.values()]};
}
const got=[[3,4,2],[4,4,4],[4,5,4]].map(t=>analyze(...t));
console.log(JSON.stringify(got));
```

Expected: at n=3,p=4, 12 classes and 12 chart optimizers. At n=4,p=4 and 5, respectively 176 and 695 classes, and in both cases 48 chart optimizers, all with zero normalized directional discrepancy.

## Exact cycle-gap replay

```js
const assert=require("node:assert/strict");
function failures(m){
 const h=(m-1)/2,bad=[];
 for(let k=2;k<m;k++){
  let ok=false;
  for(let t=h;t>=1;t--){
   const r=k*t%m;if(h<r&&r<=h+t){ok=true;break;}
  }
  if(!ok)bad.push(k);
 }
 return bad;
}
for(const m of [3,5,17,257,65537])assert.deepEqual(failures(m),[]);
for(let m=3;m<=3001;m+=2){
 if(Array.from({length:Math.floor(Math.sqrt(m))-1},(_,i)=>i+2).some(i=>m%i===0))continue;
 assert.deepEqual(failures(m),m===7?[3,5]:[]);
}
for(const k of [3,5]){
 const I=[0,1,k];
 const bit=(w,x)=>w>>((x+70)%7)&1;
 assert(Array.from({length:128},(_,w)=>w).some(w=>
  Array.from({length:7},(_,j)=>j).every(j=>
   I.some(i=>!bit(w,j+i))&&I.some(i=>bit(w,j-i)))));
}
```
