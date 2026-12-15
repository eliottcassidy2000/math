# Two endpoint clocks over a binary Pascal interior

[Euclid's even-spacing companion law](https://github.com/eliottcassidy2000/abstract-structures/commit/57db6dc4c919088d5c366d88d723b58dbe41d01a) is an exact special case. The endpoint recurrence extends to all spacings and any number of interior pulses, provided those pulses have the same height. No prime realization or infinite cap is assumed.

Let the finite seed have sites 0,...,n, n≥2. Give the endpoints arbitrary nonnegative heights w,v and let the interior have values in {0,h}, h>0. Fold the *interior by itself*, treating it as a width n−1 binary word after dividing by h. Let L and R count the number of leading and trailing ones, respectively, in its rows of widths n−1,n−2,...,1 (count the final site on both sides). Set F_h(s)=|s−h|. The full seed apex is exactly

    |F_h^L(w) − F_h^R(v)|.

**Proof.** Before the final fold, each endpoint's neighbor is an untouched interior cone: at stage t≤n−2 the left neighbor sees sites 1,...,1+t and the right neighbor similarly excludes both original endpoints. Its height is h times the binary XOR evolution of that interior, because absolute difference on {0,h} is XOR. An interior boundary zero does nothing to its endpoint register; a one applies F_h. At depth n−1 the two registers are the only cells left, so their absolute difference is the apex. This proof also explains what fails with mixed interior amplitudes: neighboring updates no longer apply a single common involution/clock.

## Cold endpoints and the carry-free test

If w,v≤h, F_h is an involution on both registers, and only L+R mod 2 matters. Write the interior bits as b_j, 1≤j<n. By binomial hockey-stick and then Pascal, the left and right time-count parities have combined coefficient binom(n−1,j)+binom(n−1,j−1)=binom(n,j) mod 2 on b_j. Thus the controlling bit is the single Lucas/Pascal read over all interior pulses, at depth n. If the bit is zero the apex is |w−v|; if one it is |h−w−v|. The two outputs can coincide, in which case that bit is not needed.

For a single interior pulse at j=r, put s=n−r. The two exact clock lengths count t in [0,n−2] whose set of one-bits contains, respectively, r−1 or s−1. In the cold regime the controlling bit is one exactly when r & s = 0: the sum of the two spacings has no carry in binary. For r=2 and even s≥4, the counts are (s/2,1), recovering Euclid. For r=2 and odd s≥3 they are ((s+1)/2,2); in particular the right endpoint pays twice, not once. The formula works above the interior height as well: F_h subtracts h repeatedly until a register lies in [0,h], after which the clock is two-periodic.

For the actual shorter cone (2,0,h,0,0,0,14) at spacings (2,4), the counts are (2,1). The hot right endpoint explains why the cap-four safe set for variable h is the two-sided interval [8,20], rather than the simple cold endpoint truth table. This is not evidence for an unrestricted prime cap.

## Replay

```js
function apex(a){while(a.length>1)a=a.slice(1).map((v,j)=>Math.abs(v-a[j]));return a[0];}
function f(x,h,k){while(k--)x=Math.abs(x-h);return x;}
let cases=0;
for(let n=2;n<=10;n++)for(let u=0;u<(1<<(n-1));u++){
 let b=Array.from({length:n-1},(_,i)=>u>>i&1),a=b.slice(),L=0,R=0,t=0;
 while(a.length){L+=a[0];R+=a.at(-1);a=a.slice(1).map((v,j)=>v^a[j]);}
 for(let j=1;j<n;j++)if((j&n)===j)t^=b[j-1];
 if(t!==((L+R)&1))throw Error('clock parity');
 for(let h of [1,2,4])for(let w=0;w<=5;w++)for(let v=0;v<=5;v++){
   const actual=apex([w,...b.map(x=>h*x),v]);
   if(actual!==Math.abs(f(w,h,L)-f(v,h,R)))throw Error('endpoint');
   if(w<=h&&v<=h&&actual!==(t?Math.abs(h-w-v):Math.abs(w-v)))throw Error('cold');
   cases++;
 }
}
console.log(cases);
```
