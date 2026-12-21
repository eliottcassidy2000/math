# The sharp four-tick Gilbreath reset cap needs a nonlinear cut

Extend [Shannon's three-tick and binomial cap bounds](https://github.com/eliottcassidy2000/math/blob/99dc1c39cfe917a39f25a51f7596c32371a3aba2/research/shannon-gilbreath-three-tick-great-grandparent-cap-and-binomial-cuts.md). With four rectangular ancestor caps A,G,C,D at the last reflection, the exact unmarked four-tick maximum is
```
R = min(A, G, floor((A+C)/2), floor((2A+D)/3), max(2C,D)).
```
If D=0, round R down to even. The last max term matters: (A,G,C,D)=(8,5,0,0) gives zero although all the earlier cuts permit four. At (5,3,1,0) the exact bound is two.

## Necessary bounds

Let a,b,c,d be the four consecutive heights at the reflection, and write q,r,s for the predecessor's next three temporal heights. Then the four-tick height is at most H=a−q−r−s, since no later tick reflects. To bound a nonnegative H, the exact absolute differences give
```
b ≥ a−q,          |b−c| ≤ q+r,
|c−d| ≤ |b−c|+r+s ≤ q+2r+s.
```
These give the three-tick bounds and d≥a−3q−3r−s, hence 3H≤2a+d. More importantly, the same data give
```
H+r+s ≤ b ≤ c + |b−c| ≤ c+|c−d|+r+s.
```
Therefore H≤c+|c−d|=max(2c−d,d)≤max(2C,D). The binomial cuts alone miss that inequality. Also H≡d mod 2: the XOR of the four temporal heights of the predecessor is the fourth ancestor bit, by the mod-2 binomial recurrence. In particular D=0 forces an even formal maximum. The starting x can only lower the height further; taking x=0 will attain the cap.

## The same pair of equal differences realizes every positive maximum

Take H equal to the asserted positive bound. If H≤D set u=max(0,H−C), and choose
```
(a,b,c,d)=(H+u,H,H−u,H).
```
If H>D set u=max(0,H−C,ceil((H−D)/2)), and choose
```
(a,b,c,d)=(H+u,H,H−u,H−2u).
```
In the second case max(2C,D)≥H forces C≥ceil(H/2); moreover either D≥1 or H is even. Hence u≤floor(H/2), so d≥0, and d≤D by construction. In both cases u≤A−H by the two averaging bounds, while b≤G and c≤C. The three first differences all have magnitude u, so the predecessor's next three heights are u,0,0. Starting the target at x=0, its first update reflects, the next subtracts u, and the remaining two subtract zero. This attains H with no further reflections. The formula thus gives the exact cap over the full integer box.

For use in a full last-reflection ledger, retain the old shorter terms and add this cap after r+4 for every reflection at r with at least four ticks remaining. Charge only the parity suffix after that time. The result is a local refinement; no improved actual-prefix width or infinite conjecture is claimed here.

```js
function cap(A,G,C,D){
 let R=Math.min(A,G,Math.floor((A+C)/2),Math.floor((2*A+D)/3),Math.max(2*C,D));
 return D===0?R-(R&1):R;
}
const R=14, w=R+1, idx=(a,b,c,d)=>((a*w+b)*w+c)*w+d;
const m=new Int16Array(w**4);
for(let a=0;a<=R;a++)for(let b=0;b<=R;b++)for(let c=0;c<=R;c++)for(let d=0;d<=R;d++){
 const q=Math.abs(a-b),z=Math.abs(b-c),r=Math.abs(q-z),s=Math.abs(r-Math.abs(z-Math.abs(c-d)));
 m[idx(a,b,c,d)]=Math.max(0,a-q-r-s);
}
for(let a=0;a<=R;a++)for(let b=0;b<=R;b++)for(let c=0;c<=R;c++)for(let d=0;d<=R;d++){
 const i=idx(a,b,c,d);
 m[i]=Math.max(m[i],a?m[idx(a-1,b,c,d)]:0,b?m[idx(a,b-1,c,d)]:0,c?m[idx(a,b,c-1,d)]:0,d?m[idx(a,b,c,d-1)]:0);
 if(m[i]!==cap(a,b,c,d))throw Error([a,b,c,d,m[i],cap(a,b,c,d)]);
 const H=m[i];
 if(H){
  const q=H<=d?Math.max(0,H-c):Math.max(0,H-c,Math.ceil((H-d)/2));
  const av=H+q,bv=H,cv=H-q,dv=H<=d?H:H-2*q;
  if(av>a||bv>b||cv>c||dv>d||Math.min(av,bv,cv,dv)<0||Math.abs(cv-dv)!==q)throw Error("witness");
 }
}
console.log({boxes:w**4,difference:[cap(5,3,1,0),cap(8,5,0,0)]});
```
