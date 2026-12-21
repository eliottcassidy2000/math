# A center-bit collision on one fixed shore lies on one exact line

[Neményi's bimonotone census](https://github.com/eliottcassidy2000/math/blob/9a1b8ab1af2d2dee15fe937f2ba0e00b40df50fd/research/nemenyi-chan-pak-one-apex-bimonotone-gap-sweep.md) finds 3,192,410 attained values with both center bits at N=2^25. **None can keep a left shore fixed. At most one value per scale can keep a right shore fixed.** We classify the latter exactly and connect its occurrence across scales to the binary digits of 1−1/sqrt(2). This says what a representation must change, not whether a target is attainable by two apexes.

Use the [complete Ferrers chart](https://github.com/eliottcassidy2000/math/blob/521894a110ccb23a0da515ef348b7c907b387a1b/research/chan-pak-all-one-apex-width-gap-complete-census.md): N=2^r, M=N/2, r≥5, x,y in [0,M), center bit z, gap L=3N/2<f_z<U=9N/4. Write f_1(x,y)=f_0(x,y)−C(x,y), where C=ceil(x/2)+ceil(y/2). A hit always has y<N/3: f_z≤N(x−y)−xy+R(y), and setting x=M−1 and R(y)≤M−1 makes this upper bound smaller than L when y≥N/3. In particular C≤5N/12+1 on all relevant right shores.

## 1. Exact collision condition

If the left shore x stays fixed, changing y by one already lowers f_0 by at least 3N/4 by bimonotonicity, whereas the center penalty is at most N/2. So equality between different center bits is impossible at fixed x: at equal y the penalty is positive in the gap, and at unequal y it cannot pay for a y-step.

Keep y fixed and suppose f_0(x,y)=f_1(x',y) in the gap. Monotonicity and the positive penalty imply x'>x. If the interval from x to x' contains a step starting at an odd x, that step alone raises f_0 by at least N−y>2N/3 (both the reversal and J increments are nonpositive at odd x). The center penalty cannot pay for it. Therefore x is even and x'=x+1. At an even x the f_0 step is 3N/4−y−ceil(x/4), so equality is equivalent to
```
y+ceil(y/2)+ceil(x/4)+x/2+1 = 3N/4.
```
Put x=2a. The two terms y+ceil(y/2), a+ceil(a/2) are each 0 or 2 mod3, according to parity. The equality first forces opposite parities of a and y, then reduces exactly to a+y=N/2−1. Conversely that line forces the required parity and equality. Thus all same-right-shore collisions, even before any counting of distinct values, are the endpoint-gap hits of
```
x=N−2y−2,     (x,y,z) ↔ (x+1,y,1−z) from z=0.
```
On this line, each increment of y lowers f_0 by at least the full gap width from the y-step alone, and x simultaneously decreases by two. So at most one y can hit the open gap. Binary search finds it in O(r²) elementary arithmetic operations on O(r)-bit integers: O(r) tests, each computing bit reversal and J in O(r) time. At r=25 there is no such collision; hence all 3,192,410 dual-center values there must change *both* shore masks.

## 2. Square-root address and a conditional density

Set gamma=1−1/sqrt(2), q=floor(gamma N), and theta={gamma N}. Along the collision line, any gap hit has y=gamma N+O(1), from the main quadratic N²−4Ny+2y². Let a(y)=R(y)/N. The [reversal approximation](https://github.com/eliottcassidy2000/math/blob/46ad60328b4d49ebd26e6384fc370dc4cc5666ca/research/heraclitus-chan-pak-one-apex-gap-asymptotic-chart-mass.md) gives J(v)=v R(v)/N+O(r). On this line R(x)=(M−1−R(y))/2 exactly, because x/2 is the (r−1)-bit complement of y. In the O(1) band y=q−j, these identities give
```
f_0(x,y)/(sqrt(2)N) = 2(theta+j) − 5/4 + a(y) + O(r/N).
```
Therefore asymptotically only j=0 or j=1 is possible. The test is
```
5/4+3/(2sqrt(2)) < 2(theta+j)+a(q−j) < 5/4+9/(4sqrt(2)),
```
up to the stated vanishing error. For j=0 this forces theta near the upper end, and for j=1 near the lower end, so their event regions are disjoint.

**Conditional statement.** If gamma is normal in base two, the scale density of same-right-shore collisions is 3/(8sqrt(2)). For fixed k, the low k bits of q−j and the future digits determining theta are jointly equidistributed, by finite-word normality and translation modulo 2^k. After letting k grow, a(q−j) is uniform on [0,1/2] independently of uniform theta, for each j separately. For any fixed value of a, summing the j=0 and j=1 interval lengths in theta is just the single interval length 3/(8sqrt(2)) over theta+j in [0,2]. Its endpoints stay in that range. The sets of boundary points have measure zero, so neither truncating the digits nor the O(r/N) error changes the conditional limit. This argument does not assume independence between the two a(q−j) values. No normality of gamma is proved.

## Exact finite checks

The collision line has a gap hit at 66 of the 252 scales r=5,...,256. The first are r=5,17,18,22,26,31,32; for r=5 the count is H=2191. The count of all dual-center values at a scale is a different observable and can be large.

```js
function hit(r){
 const N=1n<<BigInt(r),M=N/2n,L=3n*N/2n,U=9n*N/4n;
 function RJ(x){let v=x,R=0n,J=0n;for(let j=0;j<r-1;j++){const b=v&1n;R=2n*R+b;v>>=1n;if(b)J+=(v+1n)/2n}return [R,J]}
 function f(x,y,z){const [A,B]=RJ(x),[C,D]=RJ(y);return N*(x-y)-A+C-x*y-B-D-z*((x+1n)/2n+(y+1n)/2n)}
 let l=N/4n,h=N/3n+1n;
 while(l<h){const y=(l+h)/2n,x=N-2n*y-2n;if(f(x,y,0n)>=U)l=y+1n;else h=y}
 const y=l,x=N-2n*y-2n;
 if(x<0n||x+1n>=M||y>=M)return null;
 const v=f(x,y,0n);if(v<=L||v>=U)return null;
 if(v!==f(x+1n,y,1n))throw Error("carry");
 return {r,x:String(x),y:String(y),v:String(v),H:String(2n*(N*N+v)+1n)};
}

const rows=Array.from({length:252},(_,i)=>hit(i+5)).filter(Boolean);
if(rows.length!==66 || rows.filter(x=>x.r<=32).map(x=>x.r).join()!=="5,17,18,22,26,31,32" || hit(25)!==null || rows[0].H!=="2191") throw Error("replay");
```

This is an exact one-apex comparison and a conditional statement about binary digit frequency. It does not imply unrestricted Chan–Pak coverage.
