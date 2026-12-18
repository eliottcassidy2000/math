# Exact cyclic board count in base five with multipliers 1, 2, 3

Fix m labeled groups, require every weighted survivor sum with at least s groups to be uniform on Z/5^h, and allow the **actual integer coefficients** 1,2,3 on survivors and zero on absent groups. As usual put r=m−s+1. The exact minimum equally weighted board count is

    5^(h−1+ceil(3r/4)).

The theorem holds for every h≥1 and r≥1. It allows up to s−1 groups to have been fixed in advance. It does not assert the same for arbitrary coefficients congruent to 1,2,3 modulo 5, or for passive nonunit contributions. This closes the first non-divisor multiplier-band case of the [augmentation lower bound](https://github.com/eliottcassidy2000/math/blob/8cd7f66a37100ab3776e705ecf6a2c95dcaed45f/research/prouhet-blind-cyclic-wheel-unknown-unit-weights.md). Compare the concurrent [additive field construction](https://github.com/eliottcassidy2000/math/blob/fe17c402eed0486f75e94b8bcc9f2b341f92906a/research/prouhet-blind-one-missing-weight-exact-additive-field.md): the field circuit prevents cancellation modulo 5, but in the cyclic case we must also rule out a later, nonunit carry overrunning the pivot.

## One signed four-to-three block

Let W_j be the h-digit base-five window starting at tape position j, the lowest position numbered zero. For a block of four mobile groups at positions starting at j, their values are

    W_j, W_(j+1), W_(j+2), −2 W_j + W_(j+1) −3 W_(j+2)  (mod 5^h).

With group coefficients (a,b,c,z)∈{0,1,2,3}^4, its three integer window coefficients are A=(a−2z,b+z,c−3z). If all entries of A vanish modulo 5, then (a,b,c,z)≡z(2,−1,3,1). For z≠0 these four classes include 4, forbidden; for z=0 they are all zero. Thus a nonempty block has a unit coefficient.

At output digit k (0≤k<h), window i with nonzero A_i=5^v u can contribute only when v≤k and then its largest possible tape index is i+k−v, with coefficient u modulo 5 in the output digit. At the largest such index, the leading coefficients of all tied windows must be summed. Carries from lower indices are already functions of those lower tape digits, so a nonzero sum lets us solve this digit uniquely.

For the signed block the largest-index coefficient is always a unit:
- At digit zero only unit windows contribute, and their indices differ.
- At later digits a unit A₂ wins outright. If A₂=0, then either z=0 (ordinary separate windows), or z=1 and c=3, in which case A₁ is between 1 and 4 and wins outright.
- The remaining case is A₂=−5, which forces z=2,c=1. Its effective index is 1 and its reduced coefficient is −1. Its only possible tie is with a unit A₁=b+2; if unit this is 2,3, or 4, so the tie sum is nonzero. If A₁=5, that term has effective index zero and cannot tie.

The active window set only grows as k grows, so the maximal effective index i−v is nondecreasing. Consequently the chosen tape indices increase strictly with the output digit, even when a new carry-frontier term appears.

## Packing and exactness

Pin s−1 groups. For the r mobile groups use floor(r/4) signed blocks and give each remaining group a separate window. Put their start indices consecutively, using three indices per full block. The total number of windows is d=ceil(3r/4). The latest nonempty block determines the pivot at each digit: it has an active unit and an effective index at least its start, while every earlier block has effective indices strictly before that start. Therefore the same triangular solution works for the whole bank. Every output residue has exactly 5^(d−1) preimages in the full tape of length h+d−1, by freely fixing the other tape digits. The actual groups include all ordinary window values, so the tape-to-board map is injective.

The [cyclic interpolation lower bound](https://github.com/eliottcassidy2000/math/blob/8cd7f66a37100ab3776e705ecf6a2c95dcaed45f/research/prouhet-blind-cyclic-wheel-unknown-unit-weights.md) at p=5,u=3 gives divisibility by 5^(h−1+ceil(3r/4)), matching this construction. At r=4,h=2, this is 625 boards modulo 25, rather than the 3,125 from treating each group as a separate window.

## Exact replay

```js
function bankTest(h,r){
 const d=Math.ceil(3*r/4),q=5**h,N=5**(h+d-1),Z=[];
 function go(i){
  if(i<r){for(let z=0;z<=3;z++){Z[i]=z;go(i+1);}return;}
  if(Z.every(x=>!x))return;
  const A=[];let j=0;for(;j+3<r;j+=4){
   const [a,b,c,z]=Z.slice(j,j+4);A.push(a-2*z,b+z,c-3*z);
  }
  A.push(...Z.slice(j));const H=Array(q).fill(0);
  for(let B=0;B<N;B++){
   let y=0;for(let l=0;l<d;l++)y+=A[l]*(Math.floor(B/5**l)%q);
   H[(y%q+q)%q]++;
  }
  if(H.some(x=>x!==N/q))throw Error([h,r,Z]);
 }
 go(0);return [h,r,N,4**r-1];
}
for(const [h,r] of [[1,4],[2,4],[3,4],[4,4],[1,5],[2,5],[1,6]]) console.log(bankTest(h,r));
```

## Archive crosswalk

- [June negative OCF evaluation](https://github.com/eliottcassidy2000/math/blob/d6d9df2f24ad66bc5274157714802923bda12c18/01-canon/theorems/THM-467-negative-ocf-evaluation.md): signed coefficients can change what a scalar observer sees. Here the negative last coefficient is a physical cyclic carry choice; replacing it by a representative congruent modulo 5 need not preserve higher digits.
- [October marked reanchoring kernel](https://github.com/eliottcassidy2000/math/blob/63fab03129c5b19595a7aed56caeb25c374ee484/05-knowledge/results/reanchoring_kernel_20261018c.md): moving the anchor requires tracking the old label and the carry. The moving pivot here is the highest tape index after subtracting a valuation, with an explicit tie test.
- [November Chan–Pak matched sliding core](https://github.com/eliottcassidy2000/math/blob/a56989f3e0d9b3f0e879e2293d27e6d51f6184ff/05-knowledge/results/chanpak_window_descent_20261115/MATCHED_SLIDE.md): a sliding window is useful because a specified marked coordinate remains readable during the move. A plain count of mobile groups misses the tied fourth one in this construction.

This is an exact equally weighted synthetic sampler, not a prime-conditioned distribution.
