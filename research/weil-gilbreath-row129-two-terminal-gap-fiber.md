# The exact row-129 merger with two free terminal half-gaps

The [one-gap fiber](https://github.com/eliottcassidy2000/math/blob/52a1f0a08654d2ac02bbea979dff7287e3ddb2e4/research/weil-gilbreath-row129-entire-terminal-parity-fiber.md) froze the ancestry of prime 80,420,117 and replaced the final half-gap. Now freeze the ancestry only through **80,420,113**, and let the next two positive integer half-gaps u,v be synthetic. The original penultimate half-gap is u=2.

Let B be the old right diagonal and C(u) the new diagonal after appending u. Write H(u)=Σ_{i=0}^{128} C_i(u). Retain the coarsest parity mark v≡u (mod 2), which is necessary for output 1. For every u from 1 through **91**, the complete fiber of that output is exactly
```
positive v ≡ u (mod 2),   v ≤ H(u)+1.
```
Thus these 91 contiguous parity intervals contain **58,263** pairs. The old u=2 slice has H+1=78. At u=91, the upper bound is 4,587. For **every u≥92** the interval from its first positive parity mark through H(u)+1 fails to collapse: its first mark already gives u−89−(u mod 2)≥3, while its last mark gives 1. This is a sharp threshold for the *whole* interval to merge, not the claim that there are no successful v for u≥92.

**Why the threshold is provable.** Above H+1, the second half-gap never reflects and the final value is v−H>1. Below that bound the parity-progression update from the one-gap note proves all 91 complete collapses by only 91×129 interval updates, no enumeration of intermediate v and no primality filter on either new endpoint. For the infinite failure direction, the old diagonal sums to 89 through B_127. For u≥92 there is therefore no reflection when appending u up to row 128, and C_i=u−Σ_{j<i}B_j. On the second append, if its current value x at an even index i is ≤C_i, the next two cells equal
```
||x−C_i|−C_(i+1)| = |x−B_i|.
```
This pairing cancels u. Direct replay of 64 pairs at u=92 on the two starting marks v=1,2 verifies x≤C_i, with minimum slacks 3 and 4 respectively. Pair outputs are then independent of u, and increasing u only helps the induction. The paired outputs at row 128 are 1 and 0 for starting v=1 and 2. The final fold at C_128=u−89 yields the claimed obstruction. The uppermost allowed mark H+1 is always of the right parity and its no-reflection output is 1.

This is a finite-ancestry width statement, with an infinite quantifier only over synthetic replacements at its boundary. It does not give prime-gap bounds or conclusions for arbitrary earlier histories.

## Replay (JavaScript)

```js
const parity=x=>((x%2)+2)%2;
function prime(z){if(z%2===0)return z===2;for(let p=3;p*p<=z;p+=2)if(z%p===0)return false;return z>1;}
const P=[80420113];if(!prime(P[0]))throw Error("anchor");
for(let z=P[0]-2;P.length<141;z-=2)if(prime(z))P.push(z);
P.reverse();let a=P.slice(1).map((p,i)=>(p-P[i])/2),B=[];
for(;a.length;a=a.slice(1).map((x,i)=>Math.abs(x-a[i])))B.push(a.at(-1));
let total=0;
for(let u=1;u<=91;u++){
 const C=[u];for(let i=0;i<128;i++)C.push(Math.abs(C.at(-1)-B[i]));
 const H=C.reduce((x,y)=>x+y,0);let l=u%2?1:2,b=H+1;
 if(parity(l-b))throw Error("parity");
 total+=(b-l)/2+1;
 for(const q of C){const m=q>=l&&q<=b?parity(l-q):Math.min(Math.abs(l-q),Math.abs(b-q));
   b=Math.max(Math.abs(l-q),Math.abs(b-q));l=m;}
 if(l!==1||b!==1)throw Error(u);
}
if(total!==58263)throw Error(total);
for(let v=1;v<=2;v++){
 let f=v,S=0,margin=Infinity;
 for(let i=0;i<128;i+=2){margin=Math.min(margin,92-S-f);f=Math.abs(f-B[i]);S+=B[i]+B[i+1];}
 if(S!==89||f!==v%2||margin!==v+2)throw Error("large u");
}
// Modulo two the output is linear in the input parities, and its last two
// coefficients are both one because 129 is odd. The additive constant
// is one, witnessed by the same-parity row computed above.
```
