# Joint prime wheels close three more bounded two-toll rib cases

We extend [Ramanujan's cap-three missing-seven theorem](https://github.com/eliottcassidy2000/math/blob/6309b10d3ef441ed075ec4f49b4d355f65c11134/research/ramanujan_gilbreath_depth_one_two_toll_cap_three_prime_seven.md). The local model is exactly two charges per rib, both one unit, at depths zero and one. The positive inside gaps divided by m must start and end at 1 and adjacent heights must differ by exactly one. They are bounded by C. These are conditions on a fixed prime run; no conclusion about where a wall spine visits follows.

| Cap C | Missing prime wheel | Sharp length bound for that wheel | All-prime cutoff for m=3 |
|---|---:|---:|---:|
| 4 | 5·7 | 15 | 15 |
| 5 | 5·7·11 | 35 | 35 |
| 6 | 5·7·11·13 | 43 | 41 |

The last column is unconditional as an upper bound on actual consecutive primes (all above the test primes). Its maximum is attained by admissible offset templates, not claimed attained on consecutive primes without Dickson. At cap six all eight distinct length-43 words passing the indicated wheel fail another prime-local test; there are four admissible length-41 words. At cap four there are nine admissible length-15 words; at cap five there are two length-35 words. Thus the cap-four loop modulo seven has no unbounded continuation when the independent missing prime five is also enforced. At cap five the same wheel 35 still allows unbounded modeled length, but adding eleven closes the cycle.

## Exact automaton and exhaustiveness

Let W be the squarefree product of tested odd primes not dividing m. Normalize the current prime position by dividing by 2m modulo W. After the first gap 1, a state (s,g) records the unit residue s and the last gap g. There is an edge (s,g)→(s+h,h) for h=g±1 in [1,C] when the new residue is a unit. Start at (s,1) with s−1 also a unit, and allow termination only at a gap-1 state. Paths from the starts to the ends are exactly the modeled words with their initial position. Remove unreachable and non-coaccessible states. A directed cycle in the remainder is necessary and sufficient for arbitrarily long words; otherwise count the longest path starting in the designated starts, with initial length one. The three acyclic trimmed graphs have respectively 48, 390 and 3230 states. The replay below independently filters the distinct finite words by all missing primes at most n+1, because n+1 inside positions cannot fill a larger prime modulus. For m=3 the other prime 3, as well as 2, is already absorbed by the common reduced class mod 6.

For the length-15 witness one may use (1,2,3,2,3,2,3,2,3,4,3,4,3,2,1). Its unshifted prefix sums miss 4,5,9,4 modulo 5,7,11,13 respectively. The replay finds a fully admissible witness for each remaining row. The conditional passage to **maximal consecutive prime runs** uses the same separation as the earlier tent: CRT supplies a reduced inner class, e.g. 1 mod 6, and chooses two positive exterior gaps so their slots both lie in class 5 mod 6 and avoid the finitely many other relevant small primes. At every larger prime there are too few named slots for an obstruction. Use distinct auxiliary primes larger than the full diameter to force each omitted position composite without making a named position zero. Dickson for the resulting admissible progression of translates would then realize the packet. None of these arithmetic constructions gives a wall bound.

## Why some finite wheel always works for a fixed cap

Choose a finite odd wheel W coprime to 2m with W>Cφ(W); such wheels exist by the divergence of the prime harmonic sum, even after deleting the factors of 2m. Any cycle advances by a positive multiple jW, visiting at most jφ(W) unit positions in the interval of advance with one endpoint omitted. Since each gap is at most C, it advances by at most Cjφ(W), contradiction. So the full bounded-gap graph is acyclic without even using the adjacency rule ±1. This contrasts with the [unbounded bilateral ramp](https://github.com/eliottcassidy2000/math/blob/02e6427e9613e06f554f14b54707377186fe1de3/research/weil_gilbreath_two_toll_sharp_on_every_finite_prime_wheel_20261214.md); the finite cutoffs above are sharper than this density-only guarantee. The [two-height counter atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/de0820673c4d0f146347c4e63015fafc9503a874/cards/marked-ray-escape/gilbreath-two-height-rib-counter.md) distinguishes depth of an event from its magnitude; the [stretched parity ramp](https://github.com/eliottcassidy2000/math/blob/3a047647043e71069c605cc5fb979fdd0f6788f8/research/gilbreath_stretched_palindromic_parity_toll_20261214.md) is a separate case with a later marked event and cannot be screened by this depth-one automaton.

## Replay

```js
function test(W,C){
const gcd=(a,b)=>b?gcd(b,a%b):a;
const V=W*C, unit=Array.from({length:W},(_,i)=>gcd(i,W)===1),q=[],reach=new Uint8Array(V),coreach=new Uint8Array(V);
const id=(s,g)=>C*s+g-1;
const f=(i,b,back=false)=>{const s=Math.floor(i/C),g=i%C+1,h=g+b;if(h<1||h>C)return -1;
const t=(s+(back?W-g%W:h))%W;return unit[t]?id(t,h):-1};
for(let s=0;s<W;s++)if(unit[s]&&unit[(s+W-1)%W]){let i=id(s,1);q.push(i);reach[i]=1}
for(let a=0;a<q.length;a++)for(const b of [-1,1]){const j=f(q[a],b);if(j>=0&&!reach[j]){reach[j]=1;q.push(j)}}
let e=[];for(let s=0;s<W;s++)if(unit[s]){let i=id(s,1);e.push(i);coreach[i]=1}
for(let a=0;a<e.length;a++)for(const b of [-1,1]){const j=f(e[a],b,true);if(j>=0&&!coreach[j]){coreach[j]=1;e.push(j)}}
const deg=new Uint8Array(V), dist=new Int32Array(V), prev=new Int32Array(V).fill(-1);let active=0;
for(const i of q)if(coreach[i]){active++;if(i%C===0&&unit[(Math.floor(i/C)+W-1)%W])dist[i]=1;
for(const b of [-1,1]){const j=f(i,b);if(j>=0&&coreach[j])deg[j]++}}
e=q.filter(i=>coreach[i]&&!deg[i]);let best=-1;
for(let a=0;a<e.length;a++){const i=e[a];if(i%C===0&&(best<0||dist[i]>dist[best]))best=i;
for(const b of [-1,1]){const j=f(i,b);if(j<0||!coreach[j])continue;
if(dist[i]&&dist[j]<1+dist[i]){dist[j]=1+dist[i];prev[j]=i}
if(!--deg[j])e.push(j)}}
if(e.length<active)return {W,C,active,cycle:true};
const word=[];let s=null;for(let i=best;i>=0;i=prev[i]){word.push(i%C+1);s=(Math.floor(i/C)+W-1)%W}
return {W,C,active,cycle:false,n:best<0?0:dist[best],s,word:word.reverse()};
}
function admit(W,C,N){
 const gcd=(a,b)=>b?gcd(b,a%b):a, unit=Array.from({length:W},(_,s)=>gcd(s,W)===1);
 const P=[];for(let p=5;p<=N+1;p+=2)if(!P.some(q=>p%q===0)&&[3].every(q=>p%q!==0))P.push(p);
 let checks=0;const seen=new Set(),total=new Map(),admissible=new Map();let best=null;
 function dfs(r,word,pos){
   const n=word.length;if(word.at(-1)===1){
     const key=word.join(",");if(!seen.has(key)){seen.add(key);total.set(n,(total.get(n)??0)+1);
       if(P.every(p=>p>n+1||new Set(pos.map(s=>s%p)).size<p)){
         admissible.set(n,(admissible.get(n)??0)+1);if(!best||n>best.word.length)best={word:word.slice(),pos:pos.slice(),missing:P.filter(p=>p<=n+1).map(p=>[p,Array.from({length:p},(_,i)=>i).find(s=>!pos.some(v=>v%p===s))])};}}
   }
   if(n===N)return;const g=word.at(-1);for(const h of [g-1,g+1])if(h>=1&&h<=C&&unit[(r+h)%W]){
      checks++;word.push(h);pos.push(pos.at(-1)+h);dfs((r+h)%W,word,pos);word.pop();pos.pop();
   }
 }
 for(let s=0;s<W;s++)if(unit[s]&&unit[(s+1)%W])dfs((s+1)%W,[1],[0,1]);
 return{checks,total:Object.fromEntries(total),admissible:Object.fromEntries(admissible),best};
}
for(const [W,C,n,a,b] of [[35,4,15,9,15],[385,5,35,2,35],[5005,6,43,4,41]]){
 const t=test(W,C),u=admit(W,C,n);
 if(t.cycle||t.n!==n||u.best.word.length!==b||u.admissible[b]!==a)throw Error("cutoff");
 console.log(t,u);
}
if(!test(35,5).cycle||admit(5005,6,43).total[43]!==8)throw Error("sharpness audit");
```
