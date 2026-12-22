# The third quotient block cuts the square sieve by another factor 33

Let n²=m=1+HD, H=10^r, r=v_10(m−1), and suppose two decimal binary units satisfy B=mA. [Riemann's disjoint-shell sieve](https://github.com/eliottcassidy2000/math/commit/a7fdadec44c81e2ee3e3886d3f14980aeffe180e) tests modulo H². The next block is not independent; nevertheless the following bank is exact modulo H³ and yields a 33-fold sharper square-root density bound.

Write the low three blocks of A as a,p,u and those of B as a,q,v, using weights 1,H,H². The common low block a is binary and ends in 1. The middle blocks p,q are binary and have different units digits. Then
    D(a+Hp) ≡ (q−p)+H(v−u) (mod H²).
The final difference s=v−u can be any r-digit signed word with digits −1,0,1. Therefore the exact third-block bank consists of the residues
    D ≡ ((q−p)+Hs)/(a+Hp) (mod H²).
Both directions follow from the explicit block choices: unlike the second block, the actual middle input p must be kept, not just q−p. The residues automatically end in ±1. Repeated zero taps have not been counted as distinct valuations.

For r=1,...,5, the exact bank sizes are 6, 68, 1058, 21650, 481894. The trivial bound is 6·24^(r−1): a has 2^(r−1) choices, (p,q) has 2·4^(r−1), and s has 3^r. Each residue with r≥3 has eight square roots for m modulo 10^(3r), by the same CRT kernel as for the preceding shell. For r<3 there are none, since the target must have matching 2- and 5-adic valuations of m−1 and odd squares are 1 mod 8. The natural density is therefore 8 times the sum of bank size/1000^r, r≥3; omitted valuation shells are uniformly negligible since their roots reduce to n²=1 modulo 10^R for arbitrarily large R. The exact partial sum is 0.000008641055152. The remaining geometric tail is at most 2·0.024^6/(1−0.024), giving an upper bound 0.000008641446757, more than 33 times smaller than the previous sieve density. This is a local upper bound, not a global packet exclusion.

Exact replay (all intermediate integer sizes are below 2^53 for r≤5). First compute D modulo H from a and q−p. Its remaining digit block is then obtained by solving a linear congruence modulo H with p held fixed.
```js
function count(r){const H=10**r,A=[1],W=[0];for(let j=1;j<r;j++){let t=10**j;A.push(...A.map(v=>v+t))}for(let j=0;j<r;j++){let t=10**j;W.push(...W.map(v=>v+t))}let pair=[];for(let a of W)for(let b of W)if((Math.abs(a-b)%10)===1)pair.push([a,b]);let diff=[...new Set(W.flatMap(a=>W.map(b=>b-a)))];let R=new Set(),J=H*H,inv=a=>{let [x,y,u,v]=[a,J,1,0];while(y){let t=Math.floor(x/y);[x,y,u,v]=[y,x-t*y,v,u-t*v]}return (u+J)%J};for(let a of A){let a0=inv(a);for(let [p,q] of pair){let zz=((q-p)*a0 % H+H)%H;let j=((q-p-zz*a)/H-zz*p);for(let s of diff){let z=((j+s)*(a0%H)%H+H)%H;R.add(zz+H*z);}}}return R.size;}
const w=[6,68,1058,21650,481894];
for(let r=1;r<=5;r++)if(count(r)!==w[r-1])throw Error(r);
```

Archive links: [whole-radix Prouhet checks](https://github.com/eliottcassidy2000/math/commit/0ee8058f60fa14f87e3e3c561a17e89c16409d54), [rectangular carry cuts](https://github.com/eliottcassidy2000/math/commit/d3d41a6ce9b82ed4e65036b8ceb2921ef2bf10af), [named reverse Collatz lift](https://github.com/eliottcassidy2000/math/commit/473e9fd51183e577402148821a6011cad1ac85f4). The sharper sieve does not prove a square cannot have a finite packet or prove unbounded runs in pi.