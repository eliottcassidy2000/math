# A periodic hot tail need not heat the prime-3 boundary

**Finite result.** Graft either of [Euler's two exact mod-105 repaired tails](https://github.com/eliottcassidy2000/abstract-structures/blob/6e0fcfc0303f13cd70dda9e8c17ca0076bdb7198/abstract-concepts/gilbreath-marked-prime-comparisons/periodic-repair-preserving-failure.md) at every compatible phase at each of the first 512 odd primes, through 3673. Include endpoints above 7, so the only allowed prime factors of 105 occurring in the genuine prefix are the actual primes 3, 5, 7. There are 273 valid splices, 152 for the first tail and 121 for the second. Both tails are internally hot indefinitely and pass the wheel. Every one of the grafted prime-3 edges is binary from depth **88** onward. Exactly 14 splices have any nonbinary prime-3 outputs. The last, depth 87, is attained by the second tape at endpoint 397, rotated by six half-gaps. In every trial an eventually nonzero binary column occurs within 14 columns to the left of the splice. This is about these synthetic continuations, not the infinite tape of consecutive primes.

## Exact column transfer and a general binary guard

Read the half-gap tape vertically in difference depth. A column with initial value x₀ and right-neighbor trace y has recurrence xₜ₊₁=|xₜ−yₜ|. A periodic spatial suffix has eventually periodic time state, by iteration of its finite circular word. Given an eventually periodic right-neighbor trace, process its transient, then track (phase,value). This is finite because no raw entry or later difference exceeds the maximum gap. If the driving trace has period P, the P-step scalar map is 1-Lipschitz on the bounded integer interval: each absolute fold is 1-Lipschitz. On a cycle distances cannot shrink, so the cycle is an isometry on a finite line subset. An isometry there is identity or reflection (the extremes fix its action). Hence each new column's period divides 2P, and the transient at phase zero takes at most H+1 steps of that P-step map when values are bounded by H. This is an exact method, not a finite-depth extrapolation.

A stronger guard applies when a column is eventually binary and has infinitely many ones. Any preceding column decreases under each 1 whenever its own value is above 1, and stays in {0,1} once it enters that interval. It cannot then become identically zero forever: its recurrence would force the driver to do so. By induction, any finite prefix attached to the left of such a column eventually becomes binary. A hot interior repeating forever is therefore compatible with a cool anchored edge.

After all the columns in a finite binary section enter {0,1}, reset the time origin there. The generating functions over F₂ satisfy X(z)=(x₀+zY(z))/(1+z). If the right-hand binary guard has period P=2^s m with m odd, after L more binary columns the denominator divides (1+z^P)(1+z)^L. It divides 1+z^B for
```
B = m · 2^ceil(log2(2^s + L)).
```
To see this, 1+z^m has a simple factor 1+z and all its factors are simple (m odd); raising to a power of two raises every multiplicity by that power. Polynomial transient terms do not affect eventual periods. The bound is sharp for an arbitrary periodic boundary drive with one 1 per P positions: choose phase so its series is 1/(1+z^P), and no poles can be cancelled by adding the seeded term x₀. Thus clock growth past a binary guard is linear in the number of extra columns, rather than a potential factor of two per column.

**Coordinates and scope.** Start at prime 3 and use half-gaps; subtracting one from all initial half-gaps would give the same first difference row and later rows. At splice prime p, the normalized site coordinate is 53p mod 105 (53 is the inverse of 2). For each phase equal to that coordinate attach the corresponding rotation; check all residue phases of both tapes and their wrap. The replay also compares direct finite difference triangles through depth 128 on every splice. Beyond 128 the exact finite-state cycle governs the same infinite tape. No wheel with just finitely many tests ensures that a synthetic tail is the consecutive prime tail.

**Archive draws.** The [March three-strand Pascal note](https://github.com/eliottcassidy2000/math/commit/9d6fb3ba03d8db2581d8e8befdeeb510f9f5949c) suggested retaining phase when unrolling the difference array. The [summer factorial odd-core carry automaton](https://github.com/eliottcassidy2000/math/commit/cb47e3be370e1e18826d663936d5e6b5c6a50bce) suggested keeping the incoming state rather than just an output count. The [November sole-entry tournament gluing](https://github.com/eliottcassidy2000/math/commit/5f8d3c79e51be5514e4a239a28d7950385652ac6) suggested separating a certified interior class from the interface on which a splice depends. No theorem from those topics is assumed in the splice argument.

## Replay
```js
function minimal(a){for(let i=1;i<=a.length;i++)if(a.length%i===0&&a.every((x,j)=>x===a[j%i]))return a.slice(0,i);}
function tail(a){const seen=new Map(),v=[];while(!seen.has(String(a))){seen.set(String(a),v.length);v.push(a[0]);a=a.map((x,i)=>Math.abs(x-a[(i+1)%a.length]));}const k=seen.get(String(a));return [v.slice(0,k),minimal(v.slice(k))];}
function prepend(s,[pre,per]){const a=[];for(const y of pre){a.push(s);s=Math.abs(s-y);}const seen=new Map();let i=0;while(!seen.has(i+','+s)){seen.set(i+','+s,a.length);a.push(s);s=Math.abs(s-per[i]);i=(i+1)%per.length;}const k=seen.get(i+','+s);return [a.slice(0,k),minimal(a.slice(k))];}
function splice(gaps,tape){let s=tail(tape);for(let i=gaps.length-1;i>=0;i--)s=prepend(gaps[i],s);return s;}
const tapes=[[3,3,9,27,3],[3,3,48,3]].map(z=>z.flatMap(v=>[6,6,v]));
const primes=[];for(let p=3;primes.length<512;p+=2){let ok=true;for(let q=3;q*q<=p;q+=2)if(p%q===0){ok=false;break;}if(ok)primes.push(p);}
const rows=[];for(let b=0;b<tapes.length;b++){
 const a=tapes[b];let c=11;for(const g of a){if([3,5,7].some(q=>c%q===0))throw Error("wheel");c=(c+g)%105;}if(c!==11)throw Error("closure");
 for(let k=3;k<primes.length;k++){const site=primes[k]*53%105;let cur=11;for(let j=0;j<a.length;j++){
  if(cur===site){const rot=a.slice(j).concat(a.slice(0,j));let s=tail(rot),first=null;const g=primes.slice(1,k+1).map((p,i)=>(p-primes[i])/2);
   for(let i=k-1;i>=0;i--){s=prepend(g[i],s);if(first===null&&s[1].includes(1)&&s[1].every(x=>x<=1))first=k-i;}
   const last=s[0].findLastIndex(x=>x>=2); if(!s[1].includes(1)||!s[1].every(x=>x<=1)||first===null)throw [b,k,j];
   const n=128,w=g.concat(Array.from({length:n+1},(_,d)=>rot[d%rot.length])).slice(0,n+1);
   let v=w;for(let d=0;d<=n;d++){const expect=d<s[0].length?s[0][d]:s[1][(d-s[0].length)%s[1].length];if(v[0]!==expect)throw [b,k,j,d];v=v.slice(1).map((x,i)=>Math.abs(x-v[i]));}
   rows.push([b,primes[k],j,first,last,s[1].length]);
  }
  cur=(cur+a[j])%105;
 }}
}
const result=[primes.at(-1),rows.length, rows.filter(x=>x[0]===0).length,Math.max(...rows.map(x=>x[3])),Math.max(...rows.map(x=>x[4])),Math.max(...rows.map(x=>x[5])),rows.filter(x=>x[4]>=0).length];

if(String(result)!=="3673,273,152,14,87,1536,14")throw Error(result);
if(!rows.some(x=>x[0]===1&&x[1]===397&&x[2]===6&&x[4]===87))throw Error("latest witness");
```
