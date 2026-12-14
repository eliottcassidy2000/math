# Gilbreath’s terminal fold: the top safe interval and its first hole

Write \(F=F_{c_{r-1}}\circ\cdots\circ F_{c_0}\), where \(F_c(x)=|x-c|\) on nonnegative integers. Let \(S=\sum_i c_i\), \(S_j=\sum_{i>j}c_i\), and fix a terminal cap \(q\ge0\). Call \(j\) dominant if \(c_j>S_j+q\). The [reverse component read](https://github.com/eliottcassidy2000/math/blob/1b70d540953bf1093d83df9dc5941e3c9c5b13b1/research/hadamard_gilbreath_exact_reverse_reset_capacity_20261214.md) follows a marked entrance, and the [full-charge criterion](https://github.com/eliottcassidy2000/math/blob/main/research/gilbreath_periodic_driver_exact_capacity_clock.md) checks exactly a complete reset on the parity of \(S\). Here the read is the **uppermost integer component for the entire cap**, including both parity rails, and the exact next hole below it.

* If there is no dominant driver, the full set of inputs with \(F(x)\le q\) is \([0,S+q]\cap\mathbf Z\).
* Otherwise let \(j\) be the rightmost dominant driver. The uppermost component is \([S-2S_j-q,\ S+q]\cap\mathbf Z\).
* To get the nearest hole below that interval, start with \(L=c_j-S_j-q>0\), and scan drivers \(c_{j-1},\ldots,c_0\). While \(c_i<L\), replace \(L\) by \(L+c_i\). If a driver \(c_i\ge L\) is reached, freeze \(L\): the nearest hole directly below the uppermost component has length \(2L-1\) integers. Its lower endpoint is \(S-2S_j-q-(2L-1)\). If none is reached, there is no lower safe component.

Thus large early driver values move the uppermost safe interval without widening it; its width is fixed at \(2(S_j+q)\) by the *last* dominant driver. The exact neighboring hole retains a second mark, the first earlier driver large enough to expose the reflected safe component.

## Proof

For a single interval \([\ell,u]\), the inverse under \(F_c\) consists of the clipped reflection \([c-u,c-\ell]\cap\mathbf Z_{\ge0}\) and the right translate \([c+\ell,c+u]\). Starting from \([0,q]\), as long as \(\ell=0\), the pieces join (when both present) at \(c\) and the new lower endpoint is \(\max(0,c-u)\); the upper endpoint \(u\) grows by \(c\). The rightmost dominant driver is therefore the first to open a positive lower endpoint when scanning backwards. Once positive, the lower endpoint of the uppermost component only shifts by earlier drivers: its right preimage is separated from its own left reflection and from all preimages of lower components. This gives the formula for the interval. Until a reflection is nonempty there is still just one component. The first nonempty reflection ends at \(c-L\), while the top component begins at \(c+L\); exactly \(2L-1\) integers are missed. Thereafter the two highest components translate right and their intervening hole persists. A new left reflection cannot reach higher than the bottom point of the upper translates, so cannot fill that hole.

## Actual primes: a stronger finite test than the apex checks alone

Remove the initial odd gap \(3-2\); then use the positive half-gaps between consecutive primes from 3 onward. When a new half-gap \(b\) is appended, the previous right edge in increasing depth order is exactly the driver word. The old right edge is updated in place by recording the trajectory beginning at \(b\). If every half-gap apex is in \(\{0,1\}\), the original left edge stays 1: its next update is \(|1-2x|=1\) with \(x\in\{0,1\}\). The converse holds inductively, so this is the exact Gilbreath target.

For the first **32,000 actual append checks**, ending at prime **376,147**, the replay found **no dominant driver** for \(q=1\) and always \(b\le S+1\). In each check, *any* nonnegative last half-gap up through \(S+1\) is safe with the earlier prefix fixed. This tests the full entrance interval, not just the particular appended gap. It suggests a stronger two-inequality route worth testing on longer prime tables and seeking to prove, but neither inequality has been established for all prime prefixes.

The condition is not a formal consequence of successful apices on an arbitrary positive tape. For example the half-gap tape \((1,2,1,3,5)\) has all five apices at most 1, but its right edge is \((5,2,0,1,0)\). The first driver is dominant, and the full safe entrance set on that word is \([1,9]\), not \([0,9]\). Also, [Pintz-backed hot boundary prefixes](https://github.com/eliottcassidy2000/math/blob/17c603b9384bd928b11354e82981dd4ed7591553/05-knowledge/results/kaczynski_gilbreath_actual_pintz_two_hot_seam_20261214.md) rule out assuming a fixed shallow bound on the drivers. The proposed budget concerns the *entire following part of the right edge*, not a shallow temperature cap.

## Replay on the first 32,000 actual appends

```js
function run(N,M=400000){
const sieve=new Uint8Array(M+1), primes=[]; for(let p=2;p<=M&&primes.length<N+2;p++)if(!sieve[p]){primes.push(p);for(let a=p*p;a<=M;a+=p)sieve[a]=1}
if(primes.length<N+2)throw Error("small sieve");
let S=0,hot=-1,l=0,gap=-1,firstOther=null,firstBand=null, bandM=0,highM=0,maxApex=0,nOther=0;
const a=new Int32Array(N),early=[];
for(let r=0;r<N;r++){
 const b=(primes[r+2]-primes[r+1])/2;
 S=0;hot=-1;l=0;gap=-1;
 for(let i=r-1;i>=0;i--){const e=a[i];if(hot<0){if(e>S+1){hot=i;l=e-S-1;}}
 else if(gap<0&&e>=l){gap=2*l-1}
 if(hot>=0&&i<hot)l+=e;S+=e}
 if(l>0){bandM++;if(!firstBand)firstBand={r,b,lower:l,S,hot,gap,last:primes[r+2]};if(gap>highM)highM=gap;}
 if(b<l||b>S+1){nOther++;if(!firstOther)firstOther={r,b,lower:l,S,hot,gap,last:primes[r+2]};if(early.length<8)early.push({r,b,lower:l,S,hot,gap,last:primes[r+2]});}
 let x=b;for(let i=0;i<r;i++){const y=a[i];a[i]=x;x=Math.abs(x-y)}a[r]=x;
 if(x>maxApex)maxApex=x;
}
return {N,bandM,maxApex,nOther,firstOther,firstBand,highM,early,last:primes[N+1]};
}
const r=run(32000,500000);
if(r.N!==32000||r.last!==376147||r.bandM||r.nOther||r.maxApex!==1)throw Error("prime-prefix census changed");
console.log(r);
```
