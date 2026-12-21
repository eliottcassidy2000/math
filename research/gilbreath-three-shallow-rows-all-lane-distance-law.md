# Three shallow Pascal rows: exact all-lane fault distance and minimum supports

Extends [Euler's exact two-row two-lie lane threshold](https://github.com/eliottcassidy2000/math/blob/cf2b021ffde928047ca2d1f60a9f1189e5d0f066/research/euler-gilbreath-two-row-two-lie-exact-lane-length.md), [the 16-read shallow graph census](https://github.com/eliottcassidy2000/math/blob/90d0c95e3907ad54401de6618d9dad1bf94f195c/research/gilbreath-two-lie-nonsystematic-depth-frontier-shallow-census.md) and [Shannon's arbitrary-pair seven-block bound](https://github.com/eliottcassidy2000/math/blob/8ff209802e94613a04734b23daec351ef23c7cab/research/shannon-gilbreath-two-lie-arbitrary-pair-sharp-seven-block-family.md).

Let even h≥8 be the phase period and known parity. Read **every** available physical cell of relative depths 0,1,2 on a base lane of length L. No repeated physical reads. The exact distance d_h(L) is zero for L<h−1. Otherwise write
```
L=h−1+kh+j,   k≥0, 0≤j<h.
d_h(L)=8k+a_j,    a_0=3, a_1=5, a_2=7, a_j=8 for j≥3.
```
In particular the first feasible lane for two lies is length h, versus 2h−1 with only two rows. This proves the sharp all-budget threshold, rather than just the existence of some optimized bank.

The number of minimum even-phase differences is also exact, independent of k:
```
j=0: 2; j=1: 2; j=2: 4; 3≤j<h: 2(h−j)−1.
```
The supports are explicit adjacent or distance-two phase pairs. The phase geometry, including the last unseen phase, is essential.

## 1. Graph proof

The three rows read a singleton, an adjacent XOR, and a distance-two XOR, respectively. They form a graph on h phase vertices and one fixed root. Each read contributes one cut edge for a difference support S. Because total phase parity is fixed, the allowed differences have even support. If L<h−1, two phases are unseen and their pair is invisible.

At L=h−1 the visible graph is a path squared on h−1 vertices with a singleton at every visible vertex. The last phase is invisible but its parity is fixed from the others. The minimum weight is3, attained at a visible endpoint singleton joined with the missing phase. All other supports have larger weight: a visible singleton has graph degree≥2 with equality only at the two endpoints; a visible pair has at least three boundary edges; three visible vertices have at least one boundary edge unless they form the entire path (impossible when h≥8), and four or more have weight≥4.

At L=h the visible graph is a path squared on h vertices with all h singleton edges. Every proper even support of size≥4 has weight≥5; indeed its path-square boundary has at least two edges. The two-phase boundary is minimized by the adjacent pair at either path endpoint (degrees2 and3, one internal edge), giving cut3 plus two singletons. Every other pair has larger weight.

At L=h+1 the adjacent edges already form the full cyclic cycle, while the distance-two edges form their cyclic cycle(s) except for the single missing edge {h−1,1}. Phase0 has the extra singleton. The full cyclic C_h² graph has every proper even cut with both shores of size≥2 of size at least6: if the adjacent-cycle cut is exactly2, both shores are intervals with at least two vertices and there are four distance-two crossings. If the adjacent cut is≥4 and the distance-two cut nonzero, the latter has at least two. If it is zero, the support alternates around the whole cycle, giving adjacent cut h≥8. Thus a pair costs at least 2+6−1=7; every larger support costs at least9 (and the whole support weighs h+1). The four minimizers are {1,2},{1,3},{h−1,h−2},{h−1,h−3}: they cross the missing edge, have cyclic distance1 or2 and avoid phase0.

At L=h+t for 2≤t≤h−2, all three types have one full cyclic copy. The extra singleton support is 0,...,t−1; the extra adjacent edges are entirely inside that prefix; the extra distance-two edges are also entirely inside it. The cyclic base bank has weight at least8, attained by any pair at cyclic distance1 or2. A larger proper support has weight≥10, and whole-phase support costs L>8 even when h=8. The minimizers are exactly the adjacent and distance-two pairs inside the remaining suffix t,...,h−1: (h−t−1)+(h−t−2) = 2(h−t)−3 possibilities. This equals 2(h−j)−1 because j=t+1. The pair comprising the two last phases always survives.

## 2. Every additional period adds exactly eight

Increasing L by h adds one full periodic copy of each report type, irrespective of the original cut. For any nonzero even difference S the full-period contribution W(S) is at least8: for a pair cyclic distance≤2 it is8, for other pairs10, for proper even support of size≥4 it is at least10, and for the whole phase set it is h≥8. All the short-lane minimizers identified above are pairs of cyclic distance1 or2, so each meets W=8. Consequently the minimum increases by exactly8 each period, with exactly the same minimizing supports. This is a true all-scale phase recursion rather than a finite readout coincidence.

For h=6 the all-phase set dominates at some longer lengths (W=6 rather than8); h=4 is another small degeneracy. The h≥8 hypothesis makes the universal formula clean.

## 3. Replay

```js
const pc=x=>{let n=0;while(x){x&=x-1;n++}return n};
for(let h of [8,10,12,14,16])for(let L=h-1;L<=2*h+2;L++){
 let masks=[];for(let s=0;s<=2;s++)for(let i=0;i+s<L;i++){
  let m=0;for(let j=0;j<=s;j++)if((j&s)===j)m^=1<<((i+j)%h);masks.push(m)}
 let min=Infinity,count=0;
 for(let x=1;x<1<<h;x++)if(!(pc(x)&1)){
  let v=masks.reduce((a,m)=>a+(pc(x&m)&1),0);
  if(v<min){min=v;count=1}else if(v===min)count++;
 }
 let z=L-h+1,k=Math.floor(z/h),j=z%h;
 let a=j===0?3:j===1?5:j===2?7:8;
 let n=j<2?2:j===2?4:2*(h-j)-1;
 if(min!==8*k+a||count!==n)throw Error([h,L,min,count]);
}
```

Archive dictionary: the degree-two Moore cycle and its squared graph control the even boundary (the jump from distance3 to5 to7 to8); the 1/8 wedge is a first-hit constraint in the growth of the named prefix; the Ferrers staircase is literally the unused suffix of legal minimum supports. This strengthens the finite phase-information model, not the prime-height or Gilbreath leading-wall proof.
