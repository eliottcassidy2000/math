# Two Pell orbits give a square chord and a square first drop

The [earliest live square-chord orbit with a square one-hop rival](https://github.com/eliottcassidy2000/math/blob/13fa11dbbdc9bdfbac472a72577029070808dabe/research/collatz-first-even-cooling-square-and-square-rival-pell.md) [never has a square first drop](https://github.com/eliottcassidy2000/math/blob/399558047bad3731430cfa18bf4719b46a4b97f7/research/collatz-earliest-pell-square-rival-nonsquare-first-drop.md). Here swap those two marks. Keep the square chord and a genuine ordinary fresh one-hop rival, but put the second square at the drop. In the four-odd shortcut model every such seed belongs to **exactly two** Pell progressions. The least seed is 10,088,564,623. This is not a square rival construction.

## Bring the drop into the norm equation

Write n=16m−1 with m≡9 mod16. Four odd shortcuts and two halvings land at y=(81m−1)/4; one further halving is the first height drop. The [square-chord parametrization](https://github.com/eliottcassidy2000/math/blob/3617f6ca8f4f77f2fa2e8dece94bf6f479e0af2e/research/collatz-first-even-cooling-square-live-one-hop-join.md) forces the chord root to be a multiple of 5. Directly, if the drop is d², then m=(8d²+1)/81, and the chord equation n+y=(5t)² becomes
```
58d² − 405t² = 13.
```
For positive d and t in this conic, t odd implies d odd modulo 4, and the conic modulo 81 gives 8d²+1 divisible by 81. Thus m is integral and m≡9 mod16. Conversely the model with square first drop gives the conic with d,t odd. The four possible earlier odd-step chords are nonsquares modulo 4 (steps one and two), 7 (step three), and 8 (step four). The first halving chord is 3 mod 8, so the marked chord is indeed first. The other incoming edge is from (2y−1)/3, a positive integer less than n, irrespective of its square status. It meets the original path for the first time at y, since its only earlier coordinate is below n. The two square marks considered here cannot also have a square one-hop rival by the linked obstruction.

## Exhaustive reduction

Put U=58d, V=9t. Then U²−290V²=754, U≡0 mod58 and V≡9 mod18. The norm-one unit ε=579+34√290 and its inverse preserve the U divisibility and V parity. Every positive solution reduces by nonnegative powers of ε to the unique representative with α=U+V√290 in [√754, ε√754); the resulting V is nonnegative. Since ε<1158 and √754<28 this implies d<300. Checking this finite range gives precisely (U,V)=(58,3),(4002,235). In each orbit, V modulo 9 returns to its negative after six steps (the unit power has scalar coefficient −1 mod 9 and root coefficient zero), and divisibility is unchanged. Testing six steps gives exponent 4 mod 6 in the first orbit and 1 mod 6 in the second. Each orientation already has odd V. These disjoint progressions exhaust the square-chord/square-drop seeds. The first is much later than the initial admissible point of the second, which has t=30237 and d=79901. Thus
```
n = 10088564623,   y = 12768339602,
n+y = 151185²,     y/2 = 79901²,
ordinary fresh rival = 8512226401.
```
The number of such seeds up to H is log(H)/(6 log ε)+O(1), as each family uses exponent stride six and n grows like ε^(2j).

## Exact replay

```js
const a=579n,b=34n,D=290n,C=754n;
const step=([x,y])=>[a*x+D*b*y,b*x+a*y];
function root(n) {
 let l=0n,h=n+1n; while(h-l>1n){const t=(l+h)/2n;if(t*t<=n)l=t;else h=t;}return l;
}
const red=[];
for(let d=1n;d<300n;d++){
 const x=58n*d, Q=x*x-C;
 if(Q<0n||Q%D!==0n)continue;
 const y=root(Q/D);
 if(D*y*y!==Q||a*y-b*x>=0n)continue;
 red.push([x,y]);
}
if(String(red)!=="58,3,4002,235"||a*a-D*b*b!==1n)throw Error("reduction");
let q=[1n,0n]; for(let j=0;j<6;j++)q=step(q);
if(q[0]%9n!==8n||q[1]%9n!==0n)throw Error("phase");
const starts=[];
for(let q of red){
 const phases=[];
 for(let j=0;j<6;j++,q=step(q)) if(q[1]%18n===9n){phases.push(j);starts.push(q);}
 if(phases.length!==1)throw Error("residue list");
}
if(String(starts)!=="98080023079498,5759457268275,4634258,272133")throw Error("start");
const d=starts[1][0]/58n,t=starts[1][1]/9n,m=(8n*d*d+1n)/81n,n=16n*m-1n;
if(n!==10088564623n||n+2n*d*d!==25n*t*t)throw Error("witness");
```
