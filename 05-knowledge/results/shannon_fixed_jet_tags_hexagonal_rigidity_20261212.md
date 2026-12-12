# Fixed short tags cannot reach the sharp dyadic hexagonal slope

December 12, 2026. Companion to the [both-parities packing theorem](https://github.com/eliottcassidy2000/math/commit/0e31a96d1dac57bab9971747bd6b1664a37fb645) and [Fermat's finite-state fixed-tag slope](https://github.com/eliottcassidy2000/math/commit/34a177539b3f31a1d98fce3e5f2ab659fee3d6d3).

For two cutoff-\(P\) core marks and a growing square-zero population, fix the core offsets once and for all. If \(P\) is divisible by four and \(P\ge8\), **every** fixed admissible pair of offsets has a strictly larger asymptotic monomial slope than \(3P^2/16\) in units of the long cutoff. The infimum over fixed-tag slopes is still \(3P^2/16\), and it is not attained. In contrast, for \(P\equiv2\bmod4\) the cyclic tags from the preceding result attain the sharp slope with bounded overhead. At \(P=4\) fixed tags can attain it too.

## A limit packing must remember both the triangle and the shadow

Put \(P=4k\), \(k\ge2\), \(m=2k-1\), \(H=3k^2\). The top weight sees translates of a projected triangle \(T_m\). Its larger shadow \(S\), of size \(H\), has \(S-S\subseteq T_m-T_m\). Write \(\phi(x,y)=ax+by\) for the fixed tag map.

Suppose the physical interval for \(r\) projected triangles could have length \(Hr+o(r)\) along an unbounded sequence. Align the minima of the shadows with those of the triangles. The shadows are disjoint and leave \(o(r)\) holes in that interval, so there are arbitrarily long hole-free runs. Recenter at the middle of such runs and take a coordinatewise subsequence of binary center indicators. The limiting centers in \(\mathbb Z\) tile by \(\phi(S)\) and still avoid **all** nonzero differences from \(\phi(T_m)-\phi(T_m)\); these are finite-window conditions. Absorb the common alignment shift into the centers. If \(g=\gcd(a,b)>1\), restrict the tiling to one residue mod \(g\) and rescale; it suffices to use a primitive \(\phi\). There is a periodic center set satisfying both conditions: encode the two finite-window tests as allowed edges on length-\(w\) binary words for sufficiently large \(w\). A recurrent directed cycle gives a periodic solution. This retains the triangle constraint as well as the tiling; imposing the latter alone is not justified.

## Periodic packing lifts to a continuous rigid tiling

Lift the periodic center set along the primitive \(\phi:\mathbb Z^2\to\mathbb Z\); let \(C\) be the resulting set. Since \(T_m-T_m\) is the integer hexagonal ball of radius \(m\), distinct centers have norm distance at least \(2k\). In detail, a difference with nonzero projection would violate the retained projected-triangle constraint, and a nonzero difference with zero projection cannot lie in \(T_m-T_m\) because the triangle projects injectively. Therefore the closed real hexagons \(c+\{v:\|v\|\le k\}\) have disjoint interiors.

This packing is doubly periodic. If the 1D period is \(q\), the subgroup \(\{v:\phi(v)\equiv0\bmod q\}\) has index \(q\) in \(\mathbb Z^2\) and hence real covolume \(q\); it contains the kernel of \(\phi\). One period of the shadow tiling has exactly \(q/H\) centers by counting coverage with multiplicity. The real hexagon has area \(3k^2=H\), as seen by removing two right triangles from \([-k,k]^2\). The packed area in a fundamental domain is therefore exactly \(q\), so the real closed hexagons tile. A linear change of real coordinates makes them regular hexagons.

This regular-hexagon tiling is face to face. A vertex meeting the interior of another side would require sector angles \(120^\circ+180^\circ\), leaving \(60^\circ\) for the remaining tiles, impossible since the minimum angle of a tile is \(120^\circ\). Hence each side is shared in full. The forced center translations across sides generate the lattice
\[
 L=k\{(x,y)\in\mathbb Z^2:x\equiv y\bmod 3\}.
\]
For example, the translations across \(x=k\), \(y=k\), and \(x+y=k\) are \(k(2,-1), k(-1,2), k(1,1)\). They force a complete coset of \(L\) in \(C\), and that coset already occupies density \(1/H\) and tiles the real plane. No further center is possible. On the other hand \(C\) is invariant under the primitive kernel vector \((b,-a)\). A coset of \(L\subseteq k\mathbb Z^2\) cannot be invariant under this vector when \(k>1\). This contradiction excludes \(Hr+o(r)\), and therefore separates each fixed-tag slope strictly from \(H\).

Finally the unrestricted packing construction with finite but adjustable tags gives arbitrarily large finite banks with interval-to-population ratio tending to \(H\). For any one bank fix those tags and repeat its center pattern periodically, spacing the copies by an interval covering the whole bank. It then supplies arbitrarily large populations with that same interval-to-population ratio plus a bounded initial or terminal cost. Thus fixed-tag slopes approach \(H\) from above without attaining it. This is a rigidity statement about monomial recovery, not a lower bound on nonlinear jet recovery.

## Exact nonlinear cutoff at P=128

The following binary tag certifies rank 8256 at full height and 2080 at half height by exact elimination. The weighted lift in the companion note therefore gives the exact nonlinear target D(8256+2080r) for every population and every long cutoff divisible by 128. In contrast, the optimal monomial slope is 3072 in units of D, and the fixed-tag rigidity above says each fixed pair costs strictly more asymptotically.

```js
function rank(P,f){
 const N=P*(P+1)/2,mask=(1n<<BigInt(N))-1n, base=Array(N).fill(0n);
 const mul=(x,y)=>{let z=0n;while(y){if(y&1n)z^=x;y>>=1n;x<<=1n;}return z&mask;};
 let r=0,p=1n;
 for(let j=0;j<P;j++,p=mul(p,f))for(let i=0;i+j<P;i++){
  let x=(p<<BigInt(i))&mask;
  while(x){const l=x.toString(2).length-1;if(base[l])x^=base[l];else{base[l]=x;r++;break;}}
  if(!x)return r;
 }
 return r;
}

const f=0x42e11502686dc162d87cc1024bc884ac30f809420bda64eaafa7ee691f360cdc0b1192ca105103ae34bfac3ce631d8a079937072e43a4c3c1a0ec6a299861e2f1239b2cea86c7f3ed6fe339b0126207d6015bfc92a7273dfe53d9abb9b30e04e60151992a7c03821b84d4023196c28e712605d3f21318a5c1f3a4e4188bae2384b4c8086b0d98828ba45d00608e714a4a40fd23d9743fe39f811e51b52ee0f02f2ced625294626205dc84cc1de589bc9691a7679dd7df7f313f7607200d2ae4ef673dca33118b050c546d8f9d5670d75adff5531ac73853d465d21b7af1da0c27bb84540111fe5c85974f07b28058b06b5c5f134778dec658a2405c55908b1eba98b38511eae9d316c13ad152f91386d1b0f1843f8e78c40249e96173dddaa199b470496016ad6fc2d1a1fe6b23bfa3562daadebdb9d1d587ef20923c518afc8ccd930b8b306fe3ff4e423bf62ec8536bb0dbe7394b8da5271a968cbcab4f4f3d17d6226da0a0bfaf5d5ce40cfa0e18ea1b840869cb25e12397ec0eacd1dfb3b3d2ee2c6cfbc1dddccf4e01e4e1604c55f5293c2a8707fb7575f42f45f3233f430db5512155e3dee8e91077f61a8b840a2b0e1106cc575798f2cbdcc0a33014629657d2b5ecb972ba9f2c6bcd582fbeed510acb1d05b72b27fa0db34fc0b43b71bc0d8a91a6ae0a389aad01ca68e00c8b47143e31da0d145f68622a1689162c8ddc0552c3bd26d5eb94b5a2293e11785932c0ead4dcd5df12812d7c82f96391dfe0845a7212701d9e2946bb793b5348691982c94155634b1abcfd771751a23c11d2175704262fa57b82a8ca3de6d97fcfed61715baa188effc398b1166227a3c05d83f4e440e3496d10a0ed88af990b0a51654279dc2fe2e82ecba8da21f1a336a72097f40e266f18bb45d0f02a21da563c538ee5fcbcac2f4e0a8ebde4abab5aa97995b6e266525f2d018e4c850e0425f4187ae993a7ef40a762546150ec709701fbe3e7cdf8792099db1044810b59a8ad883abcf18715de74589449bc96c327fa195b5eff574fe6c381d2b9c341645c16b9e5be6b4466ba15b3bb7039aac81975e57043f8502ce644d2920ec407b148773da257ad783fedfa8d3ea7f6bd100ac31a70582f826cd42197e7dd70bfa56a06ca0b6bb352bebd740dd2f504e30fd5c6aa17500c4afb73372a0ee8a8538799ccbd93c1a69738ab71d1946928fb8dcd71548d6bff94df15ea3fc9207042d4ad708af9c9d9292c1369071a42c395336cdad9339869b175c6a6c49e48947b1cc90bfc0137f0f1ded0aec8534d3034a31f2e3d57381f3dbf5ab2dd0d337c0b1481cdd963c6d52671117baaee90e92549ac427e5da2b0b2c21a7615ba30ebac889a2d3a8dc2ec0243862a1127b5d24138c35ea78e62426363dbedd0eedff148ccdbf2e6aeb3c15494827ad2796e8ab6119158868fca89c2896n;
if(rank(128,f)!==8256||rank(64,f)!==2080)throw Error('rank 128');
```
