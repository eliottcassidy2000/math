# Two sharp high-fault residues and the fundamental period at row 155

Use the [76-column balanced exact-distance-40 bank](https://github.com/eliottcassidy2000/math/blob/093e4a558ae30041fb5c7ab8b9cc1a9090c1ae0b/research/gilbreath-row155-uniform-period-40-exact-76-physical-reads.md) and the [parity-corrected cut bound](https://github.com/eliottcassidy2000/math/blob/8d5533c1e766c16aa4c079b907314ca8111f49f9/research/gilbreath-row155-all-lies-uniform-cut-period.md) on the same 20 feasible row-155 words.

The cut bound is ceil((19d+9)/10) for odd distance d. Delete masks (29961, 7794, 25211, 31757) from the 76-column bank. Direct replay gives 86,64,14,26 pairs at distances 37,38,39,40, respectively. Deleting only mask 30416 instead gives 100 pairs at 39 and 90 at 40. These meet the lower bounds 72 and 75, respectively. Appending additional exact-distance-40 blocks proves the sharp formulas for all k≥0:
```
f(40k+37)=76k+72   (18+20k lies)
f(40k+39)=76k+75   (19+20k lies)
```

**The eventual period in the lie count is fundamentally 20, not just at most 20.** Let L(t)=f(2t+1). If L(t+P)=L(t)+Q eventually, its slope 19/5 forces Q=19P/5 and hence 5|P. For all sufficiently large t≡19 mod20 the proved equality is L(t)=19(t+1)/5−1, attaining the parity-corrected cut bound. At t+P the same equality must hold. But for t'≡4,9,14 mod20 equality is forbidden by the marked four-dimensional Fourier obstruction (append parity and compare the sixteen integral column multiplicities). Thus 20|P. Since P=20 is an eventual period from the 76-cut block, it is the smallest. This does not determine the transient in other residues.

Replay after loading C and M from the linked 76-mask note:
```js
const pc=x=>{let p=0;while(x){x&=x-1;p^=1}return p};
for(const S of [[29961,7794,25211,31757],[30416]]){
  const N=M.slice(), hist={};
  for(const m of S){let i=N.indexOf(m);if(i<0)throw Error("missing");N.splice(i,1)}
  for(let i=0;i<C.length;i++)for(let j=0;j<i;j++){
    let d=N.reduce((s,m)=>s+pc((C[i]^C[j])&m),0);
    hist[d]=(hist[d]||0)+1;
  }
  console.log(N.length,hist);
}
```
The arithmetic-tensor connection is specific: the averaged cut tensor supplies the slope, but the integral multiplicities on one marked four-space determine the exact period of the optimal nonlinear finite-language measurement problem. This does not assert a prime-adjacency or infinite Gilbreath result.
