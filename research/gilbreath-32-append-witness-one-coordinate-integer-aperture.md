# Exact one-coordinate aperture for the 32-append prime cooling delay

The longest delayed immediate-return failure in the [depth-122 scan through a billion](https://github.com/eliottcassidy2000/math/blob/26758ffdfe40ed022ad65a95fa736b547aeeb062/research/gilbreath-depth122-one-billion-recovery-exceptions-and-high-branch.md) starts at 721,387,999. It turns hot at half-gap length 124 and first cools again at length 156. Its first 34 depth-122 entries (indexing from zero) are:
```
1 11 11 15 16 0 1 1 1 0 1 0 1 0 0 1 0 0 1 0 0 0 0 1 0 1 1 1 1 1 1 0 1 1
```

Both nonbinary even entries are named: index 2 has height 11 and index 4 has height 16. Holding the other 33 entries fixed and replacing height 16 by a nonnegative integer x leaves the first three observed apices (1,10,10) unchanged. Yet the exact recovery behavior is:

* x=0 or 2 first cools at length 127, 29 appends sooner than the actual word.
* Just **x=16 or 18** first cool at exactly length 156.
* Just **x=20 or x≥52** remain hot through length 156 inclusive.
* Every other nonnegative integer first cools earlier than length 156. There is no monotonicity: x=17 cools at length 150, x=18 at 156, and x=19 again at 150.

Thus this late window's long delay depends on the actual height of the second named even-lane site, not just its parity or its presence as a hot site. This is a controlled change in an already formed integer row, not an assertion that the modified tapes come from primes.

## Exact all-integer proof

At depth j of the 34-site row the left value gives the apex at half-gap prefix length 123+j. Only the first j+1 original cells can affect it. Track each current value as integer-affine pieces in x; subtract on common intervals, and split at the zero crossing before taking the absolute value. Remove x from the surviving set the first time its value is at most one. No finite cap on the replacement height is used.

```js
const row = [1,11,11,15,16,0,1,1,1,0,1,0,1,0,0,1,0,0,1,0,0,0,0,1,0,1,1,1,1,1,1,0,1,1];
function absDiff(f,g) {
  let i=0,j=0,r=[];
  function add(l,u,m,b) { if(l<=u) r.push([l,u,m,b]); }
  while(i<f.length && j<g.length) {
    const [l1,u1,m1,b1]=f[i], [l2,u2,m2,b2]=g[j];
    const l=Math.max(l1,l2),u=Math.min(u1,u2),m=m1-m2,b=b1-b2;
    if(l<=u) {
      if(!m) add(l,u,0,Math.abs(b));
      else if(m>0) {
        const q=Math.ceil(-b/m);
        add(l,Math.min(u,q-1),-m,-b); add(Math.max(l,q),u,m,b);
      } else {
        const q=Math.floor(-b/m);
        add(l,Math.min(u,q),m,b); add(Math.max(l,q+1),u,-m,-b);
      }
    }
    if(u1<=u2)i++;
    if(u2<=u1)j++;
  }
  return r;
}
function cold(f) {
  return f.flatMap(([l,u,m,b])=>{
    if(!m)return b<=1?[[l,u]]:[];
    if(m>0)u=Math.min(u,Math.floor((1-b)/m));
    else l=Math.max(l,Math.ceil((1-b)/m));
    return l<=u?[[l,u]]:[];
  });
}
function subtract(A,B){
  for(const [l,u] of B) A=A.flatMap(([s,t])=>
    u<s || t<l ? [[s,t]] :
      [...(s<l?[[s,l-1]]:[]),...(u<t?[[u+1,t]]:[])]);
  return A;
}
let f=row.map((v,i)=>[[0,Infinity,i===4?1:0,i===4?0:v]]);
let live=[[0,Infinity]];
for(let j=0;j<row.length;j++){
  if(j>=2)live=subtract(live,cold(f[0]));
  if(j===32 && String(live)!=="16,16,18,18,20,20,52,Infinity")throw Error("155");
  f=f.slice(1).map((z,i)=>absDiff(f[i],z));
}
if(String(live)!=="20,20,52,Infinity")throw Error("156");
```

A separate parity-only intervention on the original 27 actual delayed windows helps place the witness. Replace every even entry from index 4 onward by its residue mod 2, keeping the first nonbinary even entry and all odd entries fixed. Nine first returns accelerate, eighteen are unchanged, and none slows in these 27. The largest resulting length is 133 (from start 728,409,691); the 156 witness drops to 127. These are observations about the named finite inputs under synthetic interventions, not a general monotonicity claim.
