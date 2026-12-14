# No overlapping depth-27 Rule 90 mask pair shares all four Collatz endpoints, even with an arbitrary baseline

The [zero-baseline obstruction](https://github.com/eliottcassidy2000/math/blob/099bfc971e61ff6c56870bbb12be0baa410536c4/research/fermat_collatz_pascal_mixed_gate_seam_27_127_20261214.md) leaves a question raised in the seminar: can fixed odd steps, or arbitrary initial bits on the two masks themselves, repair endpoint legality? At depth 27 the answer is **no for every overlapping translation and every baseline**. This is an exhaustive, small, exact certificate using the integer endpoint congruence, not a search cutoff on how large a positive seed may be. The same test has genuine positive examples at other depths.

Use T_ε(x)=x/2 for even x, (3x+ε)/2 for odd x, ε=±1. A binary word of length N with q ones gives
```
2^N y = 3^q x + ε B,
B = Σ_{i: bit_i=1} 2^i 3^(number of ones strictly later than i).
```
Therefore the allowed integer endpoints are the single class 2^N y≡ε B mod 3^q. This is exact, not just necessary: reverse the final step, dividing by 3 only when the word says odd; its integrality follows from that last-step congruence. The remaining word then inherits the next congruence. Choose the endpoint sufficiently large for positive integers throughout. For four words, compare B's modulo the smaller power for each pair, or against the word with most ones. Compatibility is independent of ε.

## Backward certificate for *all* baselines

Mark translates of the binary mask ((1+z)^27 mod 2) at 0 and d, 1≤d≤27, and let every baseline bit on [0,27+d] be free, including bits inside the masks. Use four tracks with optional XOR controls 00,10,01,11. Scan backwards. For each track keep the count q and partial B of ones processed so far; an odd at index i contributes 2^i·3^q and increments q. These low ternary digits are irrevocable at this point: earlier bits only add multiples of 3^q to that track. If two tracks disagree modulo the smaller 3^q, prune that node immediately. Therefore every feasible baseline would survive to a leaf. The entire scan for all 27 shifts admits **no leaf**, visiting only 56,703 compatible-prefix states. Restricting baseline ones to outside the union of the masks (the fixed-odds version) visits 3,413 states and also admits no leaf.

Shifting both masks by any common offset multiplies the window contributions by a common power of 2, which is a unit modulo powers of 3. A common fixed suffix initially factors out of the endpoint comparison, by applying the unique inverse on that suffix. A common earlier prefix cannot fix a failing ternary digit in the window. Thus neither a longer itinerary nor additional fixed bits outside this window evade the certificate. The result concerns four simultaneous corners; it does not claim that every pair of separate single-toggle words on arbitrary baselines is incompatible.

## The veto uses at most seventeen low ternary digits

One can cap each count q at K, ignore further higher contributions, and merge identical four-track capped states after every input bit. This tests exactly the relaxed condition with all endpoint congruences truncated to 3^K. The first killing precisions for shifts 1,...,27 are
```
1,2,2,2,2,4,3,3,6,6,5,9,9,10,10,10,10,12,12,12,12,14,12,14,14,16,17.
```
Thus the largest shift really still has compatible truncated words at precision 16, but none at precision 17. This is a bound on the necessary residue read, not on the size of a start.

Replay for the capped-state certificate:
```js
const g3=[1n];for(let j=1;j<=17;j++)g3.push(3n*g3.at(-1));
function capped(d,K){
 const n=28+d,Q=g3[K],u2=Array(n).fill(1n);
 for(let j=1;j<n;j++)u2[j]=2n*u2[j-1]%Q;
 let rows=[[0,0,0,0,0n,0n,0n,0n]];
 for(let i=n-1;i>=0&&rows.length;i--){
  const next=new Map(),l=+(i<=27&&(i&27)===i),r=+(i>=d&&((i-d)&27)===i-d);
  for(const row of rows)for(let b=0;b<2;b++){
   const x=row.slice(),z=[b,b^l,b^r,b^l^r];
   for(let j=0;j<4;j++)if(z[j]&&x[j]<K){x[j+4]=(x[j+4]+g3[x[j]]*u2[i])%Q;x[j]++;}
   let a=0;for(let j=1;j<4;j++)if(x[j]>x[a])a=j;
   if(x.slice(0,4).every((p,j)=>(x[j+4]-x[a+4])%g3[p]===0n))next.set(x.join(),x);
  }rows=[...next.values()];
 }return rows.length>0;
}
const thresholds=[1,2,2,2,2,4,3,3,6,6,5,9,9,10,10,10,10,12,12,12,12,14,12,14,14,16,17];
for(let d=1;d<=27;d++){const k=thresholds[d-1];
 if(capped(d,k)||(k>1&&!capped(d,k-1)))throw Error("wrong precision");}
```

## Depth 127 partial and a positive control with genuinely shared taps

At depth 127 the same unrestricted scan finishes with no compatible baseline for d=1,…,25 (32,399 compatible-prefix states in all). We make no assertion here for d=26,…,127: the smaller diagnostic cap used for those shifts was not an exhaustion.

Depth 8 with shift 8 has masks {0,8} and {8,16}, sharing site 8. Put baseline ones at 13 and 14, both outside the masks. For 3x+1 the four positive starts
```
1466368, 162901, 161024, 161109
```
all land at 101 after 17 shortcut steps, following the actual four parity words. The zero baseline would fail at this shift (8 is not divisible by 6). The marked family can therefore repair an endpoint obstruction at one depth and provably cannot at another; these are not conclusions from parity-span alone.

## Complete finite replay for depth 27

```js
const pow=[1n],two=[1n];
for(let i=1;i<=160;i++){pow.push(3n*pow.at(-1));two.push(2n*two.at(-1));}
function search(t,d,freeBase){
 const n=t+d+1,B=[0n,0n,0n,0n],q=[0,0,0,0];let visits=0;
 function f(i){
  visits++;if(i<0)return true;
  const u=+(i>=0&&i<=t&&(i&t)===i),v=+(i>=d&&i<=t+d&&((i-d)&t)===i-d);
  for(let b=0;b<=((!u&&!v)||freeBase?1:0);b++){
   const z=[b,b^u,b^v,b^u^v];
   for(let j=0;j<4;j++)if(z[j])B[j]+=pow[q[j]++]*two[i];
   let k=0;for(let j=1;j<4;j++)if(q[j]>q[k])k=j;
   if(B.every((x,j)=>(x-B[k])%pow[q[j]]===0n)&&f(i-1))return true;
   for(let j=0;j<4;j++)if(z[j])B[j]-=pow[--q[j]]*two[i];
  }
  return false;
 }
 return [f(n-1),visits];
}
for(const [t,last,free,want] of [[27,27,true,56703],[27,27,false,3413],[127,25,true,32399]]){
 let s=0;for(let d=1;d<=last;d++){const [hit,n]=search(t,d,free);if(hit)throw Error("compatible");s+=n;}
 if(s!==want)throw Error("prefix counts "+s);
}
const masks=[0,257,257*256,257^(257*256)],xs=[1466368,162901,161024,161109];
for(let j=0;j<4;j++){let x=xs[j],bits=24576^masks[j];for(let i=0;i<17;i++){
 const odd=x%2;if(odd!==((bits>>i)&1))throw Error("parity");
 x=odd?(3*x+1)/2:x/2;
 }if(x!==101)throw Error("endpoint");}
```

Three independent archive routes: [covering commensurability](https://github.com/eliottcassidy2000/math/blob/main/07-reflections/covering-commensurability-on-the-measure-route-and-the-danger-bands-7-fourier-zeros-opus-20260703.md) for keeping resonances in their native arithmetic coordinate; [formalization-driven count decomposition](https://github.com/eliottcassidy2000/math/blob/main/07-reflections/formalization-driven-decompositions.md) for explicitly distinguishing a finite exact exhaustion from a conjectural analogy; and [Keller grading preserves products and forgets atoms](https://github.com/eliottcassidy2000/math/blob/main/07-reflections/keller-grade-atoms-factorization-trees-and-harmonic-support-codex-20260816.md) for why a coarse grading does not remember whether a marked actual object realizes a full cube. The parallel with the [actual-prime hidden joint bit](https://github.com/eliottcassidy2000/math/blob/839c28ac6f3d65d9ca059fccc872d100f338e4ca/research/gilbreath_dyadic_wall_mod_sixteen_joint_gate_certificates_20261214.md) is the need to preserve the native joint legality separately from its binary response. No Collatz descent or Gilbreath wall theorem follows.
