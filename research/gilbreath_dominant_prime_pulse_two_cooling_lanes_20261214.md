# Exact two- and four-tick cooling beside a dominant prime gap

[Hadamard’s Pascal impulse and Fibonacci guard](https://github.com/eliottcassidy2000/math/commit/77b29549cf5a3e5948af00b58cc9dbf18b7a59a3) applies across the whole triangle. The two lanes next to an edge of that impulse are substantially better: they intermittently cool to the original cap, and the equal-bit comparisons on them have an exact compressed rule. This extends the [outer-ray calculation](https://github.com/eliottcassidy2000/math/commit/4070b2d09372752efe5f3640c71a310558d9b0df) to two adjacent interior lanes, and applies at all depths rather than only dyadic depths.

Start with a nonnegative gap row with entries at most B except a pulse M at index 0. Extend far enough that all entries discussed exist. Use depth r and left-end index −s, so the outside right boundary is s=−1; call its height c_r. Its cone never touches the pulse, so c_r∈[0,B]. For the three lanes s=0,1,2, let the Pascal bit be binom(r,s) mod 2 (zero for s>r). A cold height equals its debt; a hot height is M minus its debt. In the first three lanes the bits are respectively 1, r mod 2, and the second binary digit of r. Write A_r,D_r,E_r for their debts.

**Theorem.** If M>(R+3)B, then throughout these lanes up to depth R the Pascal hot/cold interpretation is valid, and
```
A_r = c_0 + ... + c_(r−1)
D_(2k+1) = D_(2k)+A_(2k)
D_(2k+2) = |D_(2k)−c_(2k)|
E_(4k+4) = ||E_(4k)−D_(4k)| + D_(4k) − c_(4k) − c_(4k+1)|.
```
In particular D_(2k)≤B; E_(4k),E_(4k+1)≤2B, independent of depth. The hot debts in these lanes are all at most (r+1)B. Reflect the statement for the other edge.

## Proof
A cell at (r+1,s) compares parents (r,s) and (r,s−1), in that order from left to right. When bits differ, the hot parent wins and debts add; when bits agree, the child is cold and the new debt is the absolute difference of the two. Temporarily use these rules to define the predicted debts even before checking the size condition.

The edge always adds c_r. In lane 1 successive steps from even r add A_r and then compare that sum with A_(r+1)=A_r+c_r. The large A_r cancels, giving the two-tick formula and D_even≤B by induction from the left neighbor of the pulse. At the even-depth return, the left/right/tie decision between the two preceding hot parents is exactly the comparison of D_(2k) and c_(2k) in reverse: the left parent wins if D_(2k)<c_(2k), and conversely. Thus a single outside-boundary reading replaces the two large hot heights without losing the winner.

Lane 2 from r=4k first takes |E_r−D_r|, then adds D_(r+1), then adds D_(r+2), then subtracts D_(r+3) in absolute value. Since D_(r+1)=D_r+A_r and D_(r+3)=D_(r+2)+A_(r+2), the four-tick formula follows. For 0≤D≤B and 0≤E≤2B, |E−D|+D lies in [0,2B]. Subtracting two c values in [0,2B] and taking absolute value keeps the new E in [0,2B]. The next cold value E_(4k+1) satisfies the same bound. The two intervening hot values satisfy E_r≤(r+1)B by the bounds on D and A. The initial cold values are actual gaps ≤B (between s=1,2 and the pulse) so the induction starts without assumptions on their ordering.

Finally each cold value in the relevant cones and comparisons is ≤2B, and each hot debt is at most (r+1)B. The stated bound on M makes every hot parent strictly greater than every cold parent. The predicted recurrences therefore agree with the original absolute differences by induction. This proves the claimed local bounds without assuming separated classes elsewhere in the triangle.

## Actual primes and scope
For each fixed R, [Pintz, Theorem 2](https://arxiv.org/html/1504.06860v1#S2) gives arbitrarily late dominant gaps among actual consecutive primes with this guard, or with arbitrarily stronger guards. Use a fixed radius large enough for both sides. Thus on a fixed-width band through any prescribed finite depth these return lanes cool to B or 2B even while the hot edge remains near M. The guard is linear in the depth for these lanes; it provides no single growing-radius prime estimate, no prescribed cold boundary c, and no assertion about the anchored prime-3 wall.

An exact check on 2,400 synthetic tapes through 81,263 depth slices compared the recurrences with direct differences.
```js
let seed=8417, trials=0, reads=0; const rng=m=>((seed=(Math.imul(seed,1664525)+1013904223)>>>0)%m);
for(let z=0;z<2400;z++){
 const R=4+rng(58),B=1+rng(98),M=(R+3)*B+1;
 const a=[rng(B+1),rng(B+1),M,...Array.from({length:R+1},()=>rng(B+1))];
 let row=a.slice(), c=[],D=[],E=[],A=[0];
 for(let r=0;r<=R;r++){
  c.push(row[3]);D.push(r%2? M-row[1]:row[1]);E.push((r&2)?M-row[0]:row[0]);A.push(A[r]+c[r]);
  if(row[2]!==M-A[r])throw Error('edge');
  if(D[r]>(r%2?r:1)*B || E[r]>((r&2)?r+1:2)*B || c[r]>B)throw Error('bounds');
  row=row.slice(1).map((x,i)=>Math.abs(x-row[i]));
 }
 for(let r=0;r<=R;r+=2){
  if(r+1<=R&&D[r+1]!==D[r]+A[r])throw Error('odd');
  if(r+2<=R&&D[r+2]!==Math.abs(D[r]-c[r]))throw Error('even');
 }
 for(let r=0;r+4<=R;r+=4)if(E[r+4]!==Math.abs(Math.abs(E[r]-D[r])+D[r]-c[r]-c[r+1]))throw Error('four');
 trials++;reads+=R+1;
}
console.log({trials,reads});
```
