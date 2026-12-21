# Terminal-only universal suffix safety is a rightmost-mark test at cap two

[Weil's full-exit theorem](https://github.com/eliottcassidy2000/math/blob/8b0114214271e1106387a898f2ed0789f6bc6fbf/research/weil-gilbreath-empty-cut-is-universal-binary-suffix.md) tests *all* diagonal exits at the cut. If we ask only that the **last** exit stay binary for every unread binary suffix, the empty-cut criterion is no longer correct. There is a different exact test when the current diagonal takes values in {0,1,2}.

Let v=(v_0,...,v_(k-1)) be the current diagonal. Reading an old bit b updates via u_(-1)=b and u_i=|u_(i-1)-v_i|. Include the empty suffix in the requirement. The last exit is binary for every suffix **iff v is zero or its rightmost nonzero entry is 1**. The count of safe k-diagonals is exactly (3^k+1)/2. These are exit diagonals, not the untransformed state vectors counted in Weil's theorem.

## Invariant and converse

If the rightmost nonzero entry of v is a 1 at j, everything after j copies u_j. Because u_(j-1) is in {0,1,2}, u_j is binary. If u_j=1, the new rightmost nonzero is a 1; if u_j=0, then u_(j-1)=1, which is itself the new rightmost nonzero unless j=0, in which case the diagonal is zero. The zero diagonal is also safe.

If the rightmost nonzero is a 2 at j, choose b so that u_(j-1) is even. This is always possible: modulo 2 the incoming height is b XOR the sum of the earlier parity bits. If that even height is 0, u_j=2 and all later entries copy it, giving immediate failure. Otherwise it is 2, u_j=0, and the new rightmost nonzero is a 2 at j−1. Repeat until failure. If the original coordinate j=k−1, the empty suffix already fails; otherwise this gives a witness of length at most j+1<=k−1.

The count follows by choosing the rightmost 1 at j (three unrestricted choices at each of j preceding sites) or the zero diagonal. In particular (2,1) is terminal-safe but not full-exit safe.

## Sharp delay and the Pascal link

For k>=2 the worst-case shortest bad suffix has length exactly k−1. Take the starting diagonal v_i=2[binom(k−2,i) odd], padded to k sites. With only even entries, a bit 1 sends all coordinates to 1 and is safe thereafter. A bit 0 instead gives the inclusive XOR prefix sum of the rescaled entries v_i/2. In generating polynomials this multiplies by (1+z)^(-1) modulo z^k. After s<=k−2 zero bits the polynomial is (1+z)^(k−2−s), whose coefficient at z^(k−1) is zero. After k−1 zero bits it is (1+z)^(-1), whose terminal coefficient is one, i.e. height 2. Every shorter suffix either stays on that zero-input trajectory or takes the permanently safe 1 branch. This gives a sharp finite delay, not prime-specific recharge.

The cap is essential: v=(3,1) has a rightmost 1 but reading b=0 gives (3,2), a terminal failure. No classification for larger magnitudes is asserted here.

## The bad suffix has a unique first-hit prefix

At an unsafe diagonal with rightmost 2, exactly one choice of the next bit gives even incoming height at that mark. The other choice gives incoming 1, hence outgoing 1, and immediately enters the invariant safe set. On the even branch either we fail now or the rightmost 2 moves left. Consequently, from an initially binary terminal that is not universally safe, the failing suffixes are precisely those beginning with **one fixed word** of length d<=k−1. With independent fair unread bits the chance of ever failing is exactly 2^(-d); this probabilistic statement is about a synthetic input model, not prime gaps.

An exact finite enumeration through k=8 gives 3^(k−1−d) initial diagonals at each shortest-failure time d from 0 through k−1. This delay census is verified only in that range; the universal classification and unique-word theorem above do not need the census.
```js
for(let k=1;k<=8;k++){
 const count=Array(k).fill(0);let safe=0;
 for(let s=0;s<3**k;s++){
  let x=s,v=Array.from({length:k},()=>{let a=x%3;x=Math.floor(x/3);return a;}),d=0;
  while(true){
   let j=k-1;while(j>=0&&!v[j])j--;
   if(j<0||v[j]===1){safe++;break;}
   if(j===k-1){count[d]++;break;}
   let b=0;for(let i=0;i<j;i++)b^=v[i]&1;
   v=v.map(x=>b=Math.abs(b-x));d++;
  }
 }
 if(safe!==(3**k+1)/2||count.some((n,d)=>n!==3**(k-1-d)))throw Error(k);
}
```
