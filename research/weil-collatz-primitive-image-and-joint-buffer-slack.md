# Primitive itinerary images with a joint high-buffer and low-pair debit

The [primitive reverse itinerary count](https://github.com/eliottcassidy2000/math/blob/3759a0b75c37a540c56bd7988eb7120ce82ebb60/research/hardy-collatz-reverse-itinerary-primitive-mod-three-budget.md), [high-buffer mark](https://github.com/eliottcassidy2000/math/blob/5bce420ff66974aca93d4d94a4f88914d38b893d/research/weil-collatz-110-high-buffer-height.md), and [compulsory low-pair count](https://github.com/eliottcassidy2000/abstract-structures/blob/be2b610c9598efaa5248a5801c997030f5e7f3f6/concepts/shared-height/collatz-return-run-slack-per-low-pair.md) can be used on the same orbit. The resulting minimum on [Banthia's 447 listed rows](https://github.com/anotb/collatz-density/blob/7c2ce7463fe6704c93c3d4f45f4f603062c4c1d4/cycles/lengths.csv) is **122,204,065,828,218** odd sites at or above twice the minimum, increasing the earlier primitive-image test by 15,349,176,220. Hardy's unlisted-period tail is already above 139 trillion and is unchanged. All conclusions are conditional on the source's trajectory and period inputs, and exclude shapes, not periods on their own.

## A simultaneous debit, not a sum of bounds

Let k be the odd period, h total halvings, m the least site, and s count odd sites at or above 2m. Normalize weights by m/x. Use the disjoint low-run blocks of up to three dominoes followed by a buffer. An in-band buffer block has slack at least 1/300 per domino, as in the compulsory-pair proof. A high buffer block with b dominoes has slack at least 5/36+(b−1)/54 relative to 3(2b+1)/4: the terminal buffer is above 9m/4, and each extra domino costs at most 40/27 instead of 3/2. Because 1/54>1/300, this covers a simultaneous charge of 61/450 for the high buffer and b/300 for the dominoes; the high-buffer charge is reduced by exactly 1/300 so its first pair is not double-counted. A leftover high site honors the same charge. Write B=max(0,2k-h-2s) for the compulsory pair floor. The normalized reciprocal sum is therefore at most

    W(s)=3k/4 − (61/450)s + 1/1000 − B/300.

This is decreasing in s. With D=h log(2)-k log(3), the cycle product implies m<W(s)/(3D). Hardy's primitive itinerary bound gives k−s < rs+4(r+1)/3+m/3^(r+1) for any r≥0. Starting from a known lower quota, freeze W there and take a maximum of the integer bounds from r=0,…,100. Iterate with the new quota. The outer log enclosure can only weaken the necessary bound, not strengthen it spuriously.

Here the [CRT rail](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/repunit-crt-columns/archive-notes.md) keeps the parity lattice and mod-3 deletion as distinct marks; [prime-gap admissibility](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/prime-gap-admissibility/archive-notes.md) gives the analogous distinction between residue-admissible words and actual trajectories; the [coupled-clock card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/coupled-denominator-rays/archive-notes.md) is used concretely by keeping both ceilings on the same s rather than optimizing each relaxation with a different phase.

## V8 replay

Read the pinned CSV into csv.
```js
const S=10n**65n;
function logI(d){let x=0n;for(let j=0n;j<70n;j++)x+=2n*S/((2n*j+1n)*d**(2n*j+1n));const den=141n*d**139n*(d*d-1n);return [x,x+70n+(2n*S+den-1n)/den]}
const [lo2,hi2]=logI(3n),[lo3,hi3]=logI(2n);
let rows=0,best=null;
for(const row of csv.trim().split(/\r?\n/).slice(1)){
 const [N,k,h]=row.split(",").map(BigInt),D=h*lo2-k*hi3;
 if(D<=0n)throw Error('precision');
 function quota(A){
   let best=0n,rBest=0n;
   for(let r=0n;r<=100n;r++){
     const E=9000n*3n**(r+2n)*D;
     const n=(3n*k-4n*(r+1n))*E-3n*A*S;
     if(n<0n)continue;
     const bound=n/(3n*(r+1n)*E)+1n;
     if(bound>best){best=bound;rBest=r;}
   }
   return [best,rBest];
 }
 let [s,r]=quota(9000n*k);
 for(let i=0;i<40;i++){
   const b=2n*k-h-2n*s;
   const [lo,j]=quota(6750n*k-1220n*s+9n-30n*(b>0n?b:0n));
   if(lo===s)break;
   if(lo<s||i===39)throw Error('iteration');
   s=lo;r=j;
 }
 if(!best||s<best[1])best=[N,s,r];
 rows++;
}
if(rows!==447||best[0]!==11115567857750527n||best[1]!==122204065828218n||best[2]!==33n)throw Error("replay");
```
