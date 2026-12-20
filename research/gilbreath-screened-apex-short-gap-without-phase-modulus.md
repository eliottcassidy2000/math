# A short-gap theorem for the screened Gilbreath staircase

[Shannon's phase theorem](https://github.com/eliottcassidy2000/math/blob/462d9993d95648f2a5affd39fe1b0157b225ebbd/research/shannon-gilbreath-screened-cone-exact-primitive-ray-phase-modulus.md) needs the LCM of all projected primitive strides to preserve exact support. For a bound on *how far away the next attainable height is*, use the very same named rows and primitive directions, but their maximum rather than their LCM.

Fix one closed depth-d comparison chamber and write all screened constraints in common-step M coordinates as integer row bounds on z, with n=d+1 and normalized apex c·z. Let N contain the input, internal and apex rows, and S be the largest |c·v| over primitive kernel vectors of n−1 independent rows of N. If S=0 there is just one height when this chamber is nonempty. Otherwise consecutive attained apex heights in this chamber differ by **at most nMS**, irrespective of the width and locations of the boxes. One can use only the rays in the sign cone of the difference between a prescribed pair of attained heights.

## Proof: retain the named increments, not every phase

Take two integral points x,y with c·(y−x)≥0. Give each row a sign according to its value on y−x, with equality for zero. The resulting cone of vectors with conforming signs contains y−x and is pointed since the input rows are included. Each extreme ray has a primitive generator v from the specified kernel list, with c·v≥0 because c is included. Conic Carathéodory writes y−x=Σ λ_i v_i with nonnegative λ_i and at most n contributing rays. Separate the integral part of each λ_i and keep the remainder w=Σ {λ_i} v_i as one increment. It is integral because the two endpoints and every integer part are integral.

Walk from x to y using unit copies of the generators and the one remainder w. Every screened, sign and input row moves monotonically between its endpoint readings, so no step leaves the chamber or violates any bound. Each primitive move increases the normalized apex by at most S, and the remainder by less than nS. This proves the claimed bound after multiplying by M. A pinned chamber of the type in Shannon's lower-bound construction can actually have a gap MS, so one cannot replace S by a constant independent of the rows.

The result does *not* bound the gap left between disjoint screened chamber supports. Apply it chamberwise; use the minimum and maximum from each chamber as the outer wall. It neither confuses normalized prime gaps with values of prime endpoints nor deduces adjacency from a small gap in the set of attainable heights.

## Small depths; how it changes the proof test

The all-positive finite-difference chart already has the maximum stride at depths 2,3,4. These maxima are 2,3,8, compared with universal phase moduli 2,6,120. Thus a nominated height between two attained ones in the same chamber has an attained height within 6M,12M,40M respectively (or half those bounds if either side is acceptable). These are bounds, not claims that the multiplier n is optimal. Unlike an all-width exact support representation, the short-gap estimate can be restricted to the signs actually imposed by two marked boundaries.

This is the staircase version of the Ferrers split: integral increments and a bounded fractional fringe, with every named gate carried through. It also uses the same primitive-kernel invariant as a Smith-normalized screen, and the same no-wrap bookkeeping as the marked Collatz wedge: endpoint agreement alone would not certify the intermediate moves. For Gauss's [single-spike admissible example](https://github.com/eliottcassidy2000/math/blob/b7f049629a4d73ba3cf3e424ca966e81608c72b4/research/gauss-gilbreath-one-spike-admissible-depth-63-64.md), an unbounded individual ray can still take arbitrarily many short steps. So the next genuine-prime constraint must limit how far a ray can run, not merely its stride.

## Exact stride replay (includes infeasible charts in the upper bound)

```js
console.log((()=>{
function gcd(a,b){a=Math.abs(a);b=Math.abs(b);while(b)[a,b]=[b,a%b];return a}
function det(A){if(A.length===1)return A[0][0];let z=0;for(let i=0;i<A.length;i++)if(A[0][i])z+=(i%2?-1:1)*A[0][i]*det(A.slice(1).map(r=>r.filter((_,j)=>j!==i)));return z}
function rows(d,mask){let n=d+1,k=0,old=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>+(i===j))),all=old.slice();while(old.length>1){const next=old.slice(1).map((b,i)=>{let s=((mask>>k++)&1)?-1:1;return b.map((x,j)=>s*(x-old[i][j]))});all.push(...next);old=next}return all}
function run(d){let mx=0,distinct=new Set(),shapes=new Set();for(let m=0;m<2**(d*(d+1)/2);m++){const all=rows(d,m),c=all.pop(),canon=r=>r.find(x=>x)<0?r.map(x=>-x).join():r.join();let key=[canon(c),...all.map(canon).sort()].join(";");if(shapes.has(key))continue;shapes.add(key);
function walk(k,A){if(A.length===d){let v=c.map((_,j)=>(j%2?-1:1)*det(A.map(r=>r.filter((_,h)=>h!==j)))),g=v.reduce(gcd,0);if(g){let h=Math.abs(v.reduce((s,x,i)=>s+x*c[i],0))/g;if(h){distinct.add(h);mx=Math.max(mx,h)}}return;}for(let i=k;i<=all.length-d+A.length;i++)walk(i+1,A.concat([all[i]]))}
walk(0,[])}return {d,mx,shapes:shapes.size,strides:[...distinct].sort((a,b)=>a-b)}}
return [2,3,4].map(run);
})());
```
