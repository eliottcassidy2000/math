# Shortest same-phase theta: span 37,038, with exact compact-layout guard costs

**FINITE-EXACT CRT result.** Add the requirement that all six roots are 271 mod 2310 to the [minimum-span integer-additive theta](https://github.com/eliottcassidy2000/math/blob/2f59385a18492a9ca9bf6d5261e42295150bfdd8/research/erdos-gilbreath-theta-minimum-admissible-integer-span.md). The shortest admissible span becomes **37,038**. Using its tape order (first prefix 3263, then prefix 5423, each with suffix order 453436, 615436, 435436), the root offsets are
\[
 \begin{array}{c|rrr}
 3263 & 6930 & 25410 & 36960\\
 5423 & 0 & 18480 & 30030 .
 \end{array}
\]
For this layout the sharp composite-guard ceiling is **79**. For the previously exhibited shortest mixed-phase layout of span 9,738, the sharp ceiling is **101**. These are guard costs *of the displayed minimum-span layouts*, not an optimization of the ceiling over larger spans, nor the ceiling of the pinned actual rows. For comparison, the [actual pinned-row problem](https://github.com/eliottcassidy2000/math/blob/5217b73d7e92025d5e2807d8178d0d3a3071afc8/research/heraclitus-gilbreath-fixed-phase-theta-either-row-pinned-sharp-guard.md) instead has only 33 variable prime forms and ceiling 53 for the cited pinned roots.

For the span minimization, reuse the previous grid enumeration with units of 2310, omit the primes 7 and 11 from the free-residue search, and replace the separation cutoff 3 with 1 (require all six roots distinct). The feasible \(N=a+c\) first appears at 16, with \(a=3,b=8,c=13\), unswapped column order and the 5423 row first. Exactly 371 geometries were visited in the stated lexicographic loop through this witness; mod 13, 17, 19, 23 left respectively 138, 3, 2, 1 labeled candidates. All later admissibility gates pass that candidate.

## Guard minima

For every prime \(p\) not in the prescribed wheel, retain only origin residues that do not hit any of the 66 retained offsets. Each residue covers a subset of the skipped offsets; at most one residue can be selected per prime. In the mixed layout an individual obstruction at physical offset 1362 forces \(p\ge71\); in the fixed layout offset 18486 forces \(p\ge61\). At ceiling 97 in the mixed layout and 73 in the fixed layout there is still no joint cover, by branching on an uncovered offset with the fewest remaining guards. At the next primes, the following origin residues give covers (unlisted primes up to 61 can use any safe residue independently):
\[
\begin{array}{c|l}
\text{mixed}&
7:5,\ 11:7,\ 13:7,\ 17:10,\ 19:13,\ 29:5,\ 31:5,\ 37:32,\ 41:1,\ 43:29,\\
&47:14,\ 53:15,\ 59:24,\ 61:4,\ 67:29,\ 71:55,\ 73:25,\ 79:3,\ 83:79,\ 89:45,\ 97:41,\ 101:89\\
\text{fixed}&
13:7,\ 17:3,\ 19:13,\ 29:18,\ 31:28,\ 37:21,\ 41:6,\ 47:5,\ 53:47,\ 59:15,\\
&61:58,\ 67:4,\ 71:59,\ 73:43,\ 79:15 .
\end{array}
\]
The univariate CRT lift is conditional on Dickson for simultaneous primality. The residue search itself is exact.

## Guard replay

Use \`T\` from the previous layout replay. For mixed use shifts [0,5610,8340,1320,6930,9660], indices [3,5,4,0,2,1], and prescribed phases 1 on 2,3,5. For fixed use shifts [0,18480,30030,6930,25410,36960], indices [3,4,5,0,1,2], and prescribed phases 271 on 2,3,5,7,11. This code returns a cover or null at any ceiling. Check null and non-null at (97,101) and (73,79) respectively.
```js
function guard(shifts,idx,wheel,phase,C){
 const retained=shifts.flatMap((x,i)=>T[idx[i]].map(y=>x+y));
 const holes=shifts.flatMap((x,i)=>Array.from({length:40},(_,j)=>2*j)
   .filter(y=>!T[idx[i]].includes(y)&&wheel.every(p=>(phase+x+y)%p)).map(y=>x+y));
 const D=[];
 for(let p=7;p<=C;p+=2){
  if(wheel.includes(p)||Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).some(q=>p%q===0))continue;
  const bad=new Set(retained.map(x=>(p-x%p)%p)),mask=new Map;
  for(let i=0;i<holes.length;i++){const r=(p-holes[i]%p)%p;
   if(!bad.has(r))mask.set(r,(mask.get(r)??0n)|(1n<<BigInt(i)));}
  if(mask.size)D.push([p,[...mask]]);
 }
 const options=holes.map((_,i)=>D.flatMap(([p,z],j)=>
  z.filter(([r,m])=>(m>>BigInt(i))&1n).map(([r,m])=>[j,r,m])));
 const memo=new Set();
 function solve(left,used,choice){
  if(!left)return choice;
  const key=left+":"+used;if(memo.has(key))return null;memo.add(key);
  let best=null;
  for(let i=0;i<holes.length;i++)if(left>>BigInt(i)&1n){
   const a=options[i].filter(([j])=>!(used>>BigInt(j)&1n));
   if(!a.length)return null;if(best===null||a.length<best.length)best=a;
  }
  for(const [j,r,m] of best){const z=solve(left&~m,used|(1n<<BigInt(j)),[...choice,[D[j][0],r]]);if(z)return z;}
  return null;
 }
 return solve((1n<<BigInt(holes.length))-1n,0n,[]);
}
const A=[0,5610,8340,1320,6930,9660],I=[3,5,4,0,2,1];
const B=[0,18480,30030,6930,25410,36960],J=[3,4,5,0,1,2];
if(guard(A,I,[2,3,5],1,97)||!guard(A,I,[2,3,5],1,101)||
   guard(B,J,[2,3,5,7,11],271,73)||!guard(B,J,[2,3,5,7,11],271,79))throw Error("guard");
```
