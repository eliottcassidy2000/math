# Exact rightmost reset hole and height envelope for a fixed Gilbreath prefix

The [anchored terminal reset interval](https://github.com/eliottcassidy2000/math/blob/86af65ed470e68d5c3633e74d04f8a54315475a8/research/gilbreath-anchored-terminal-reset-interval-and-single-marked-eight-bit-test.md) gives a sufficient whole-interval certificate. The same backward fold yields exact answers even when that certificate fails.

Take right edge c_0,c_1,…,c_m,1 of an anchored prefix ending with height 1, with c_0 odd and c_1,…,c_m nonnegative even. Set S=c_0+1+sum c_i over 1≤i≤m, P_i=sum c_j over 1≤j<i, and delta_i=c_i−sum of all entries strictly after c_i (include the final 1). Write F(q) for the new height obtained by starting at an odd terminal q≥c_0 and folding along this edge. The range including q=c_0 is a useful formal convention; a strictly increasing append has q>c_0.

## Last gap in the height-capped reset interval

Fix an odd height cap H≥1. The largest allowed terminal is S+H. If no delta_i exceeds H, every odd q in [c_0,S+H] has F(q)≤H. Otherwise let i be the **largest** index with delta_i>H. The last forbidden odd terminal *within this range* is exactly
```
  q_hole = c_0 + P_i + delta_i − H − 2.
```
In particular every odd terminal from q_hole+2 through S+H satisfies the cap, even when the whole-interval reset test fails. This last uninterrupted interval has U+1 odd integers, where U=H+sum of the old edge entries strictly after c_i.

To prove the formula, the final fold against 1 permits precisely the even inputs in [0,H+1]. Before processing the deepest failure, all suffixes are complete: if the next allowed range is [0,U] on the even lattice, folding backwards through c≤U gives [0,U+c]. At the deepest failing center c_i>U, the allowed range instead begins at c_i−U and ends at c_i+U. The last even hole is c_i−U−2. If a suffix has a last hole h and upper end V, prepending any center c shifts the upper end to V+c and the last hole to h+c: the positive inverse branch proves that h+c remains excluded, while all larger inputs up to V+c subtract c into the previously hole-free tail. Finally q−c_0 is the first fold, giving the stated expression. Above S+H one has F(q)=q−S>H by pure subtraction.

This also proves a converse to the whole-interval criterion on q≥c_0. On the actual strictly increasing domain, it gives a sharp exception: a single missing endpoint q=c_0 does not count against the certificate.

## Exact worst height in the original reset window

The maximum over odd q in [c_0,S+1] is
```
  max(1, max delta_i).
```
The exact worst height for strictly increasing appends q in [c_0+2,S+1] is instead
```
  max(1, max (delta_i − 2*[P_i=0])).
```
The upper bound in the first formula is the cap criterion. A center attaining the maximum deficit gives an exact witness q=c_0+P_i: all earlier folds are subtractions, the center is entered at zero, and its full height c_i then exceeds the sum of all later centers. This produces exactly delta_i. For the strict formula, any center with P_i>0 has that same witness. For P_i=0 and deficit at least 3, use q=c_0+2, which reaches that center with height 2 and produces exactly delta_i−2. For the upper bound take H equal to the proposed strict maximum. If any cap failure remains, its P_i must be zero, and delta_i−H can only be 2 (all deficits and H are odd). Thus the last hole is just the disallowed endpoint c_0.

For the skipped-prime edge (29,10,2,2,0,0,1), the formal worst height is 5, but the strictly increasing worst height is 3. The only hole for height 1 is q=31; every odd q from 33 through 45 resets. On the other hand an authentic prefix through 29 also accepts the *skipped-prime* replacement 37 at height 1; the new edge is (37,8,2,0,0,0,0,0,2,1). That new edge fails whole-interval completeness, but its only hole is q=37 itself, so every strictly increasing odd q through 51 still resets. Neither example is a failure at the next consecutive prime of an authentic prefix.

The [guarded boundary atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-computation/folded-boundary-read-versus-contiguous-budget.md) distinguishes the edge of an interval from its holes. Here the last hole has a closed formula, using the deepest deficient suffix rather than a residue checksum.

## Small exhaustive check

```js
function f(A,x){for(const a of A)x=Math.abs(x-a);return Math.abs(x-1);}
for(let n=1;n<=6;n++)for(let code=0;code<5**n;code++){
 let u=code,A=[];for(let j=0;j<n;j++){A.push(2*(u%5));u=Math.floor(u/5);}
 const S=A.reduce((a,b)=>a+b,1);let w=1,z=1,m=1,v=1,p=0;
 for(let x=0;x<=S+1;x+=2){w=Math.max(w,f(A,x));if(x)z=Math.max(z,f(A,x));}
 for(const a of A){const d=2*a+p-S;m=Math.max(m,d);v=Math.max(v,d-(p?0:2));p+=a;}
 if(w!==m||z!==v)throw Error('envelope');
 for(let H=1;H<=13;H+=2){
  let h=-1;for(let x=0;x<=S+H;x+=2)if(f(A,x)>H)h=x;
  let pre=0,expected=-1;for(const a of A){const d=2*a+pre-S;
   if(d>H)expected=pre+d-H-2;pre+=a;}
  if(h!==expected)throw Error('last hole');
 }
}
```
