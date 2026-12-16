# Short unreserved quartic patches zero the five low digits on both octic boards

On the [published million-width octic witnesses](https://github.com/eliottcassidy2000/math/blob/f8736bc27803322ec083e7a79225940966aab380/research/gilbreath-four-hole-octic-exact-onset-1048576.md), the exact original repair used 1,268 and 1,570 toggles. [Euler's radius-79 scale-221 patch](https://github.com/eliottcassidy2000/math/blob/c49ce809269508ae8f71d973f517b9a20e30b8b5/research/gilbreath-octic-unreserved-odd-repair-221-reduces-toggles.md) reduced the second cost to 1,458. Using several **short, unscaled** odd-payment stencils makes the two costs **988 and 960**, respectively. The choices are made to zero the lowest five base-16 digits, not to minimize the absolute residual. All the new slots are unreserved, and the original complete probe-polynomial verification still runs. An existing reserved bank is still used for the high digits; these are not minimum-cost claims.

A patch (t,drop,add,pay) toggles both sites t±r for every listed radius. The added and removed four-radius sets have equal square sums. Thus centered odd moments vanish by reflection and the lower moments really are unchanged; the fourth binomial payment is the difference of their positive-radius fourth-power sums divided by 12. All radii are **at most 64**. The shorter footprint does not contradict the radius-79 minimum for the literal +1 stencil: these are odd payments of other magnitudes.

| Shape | New payments | Net payment | Resulting old-bank residual | Repair toggles |
| --- | --- | ---: | ---: | ---: |
| (16,320) | −96,747; +42,509 | −54,238 | −27,910,113,574,518,784 | 988 |
| (32,192) | −542,633; −604,695; −461,157 | −1,608,485 | −36,552,634,590,560,256 | 960 |

Both residuals are divisible by 16⁵. The final numbers of distinct reversed pairs remain 45,070 and 40,926. For (32,192) the three short switches alone already correct the odd parity, unlike the first board where their combined payment is even.

## Replay with the original bank

In the original `close` loop for `k=1,...,4`, insert this at the top of the loop, before initializing `q=rem[k]`. Keep the original direct Taylor check. Replace expected repair counts by 988 and 960.

```js
if(k===4){
 const patch=[[[15628,[1,9,31,45],[14,18,28,42],-96747],[127384,[9,25,33,51],[10,14,40,50],42509]],[[119359,[4,16,50,64],[15,37,45,57],-542633],[15823,[13,17,61,63],[2,48,52,56],-604695],[116928,[6,26,46,60],[27,33,47,49],-461157]]][which];
 for(const [t,drop,add,pay] of patch){
  const before=rem.slice(), seen=new Set();
  for(const [A,e] of [[add,1],[drop,-1]])for(const v of A)for(const j of [t-v,t+v]){
   if(j<0||j>=b||reserved.has(j)||seen.has(j))throw Error("bad slot");
   seen.add(j);put(j,e);repairs++;
  }
  if(rem.slice(0,4).some((v,j)=>v!==before[j])||before[4]-rem[4]!==BigInt(pay))
   throw Error("patched jet");
 }
 if(rem[4]%16n**5n)throw Error("low digits not zero");
}
```

The search that suggested these addresses first recorded the two occupied/unoccupied symmetric radius banks at a center. It indexed four-radii subsets by equal square sum and fourth-power residue modulo 24, then combined payments on disjoint supports to target the low base-16 residue of the existing residual. Optimality of either the sampled candidates or the full repairs is not part of the result.

**Archive transfers.** [The prime-layer clock gluing code](https://github.com/eliottcassidy2000/math/commit/9f052ff5326c397f2ad4acab752b682d805f5923) keeps information at each residue layer: here the objective is the low five digits, not the scalar size of the residual. [The physical dyadic endpoint checks](https://github.com/eliottcassidy2000/math/commit/70bfdcac6eff440096524c647d9875a3b2d08307) distinguish a valid parity combination from a usable physical address; the patches likewise test actual pre-repair occupancy and reservations. [The sextic frozen onset](https://github.com/eliottcassidy2000/math/commit/c2065b057417893a674bb513803911fdeee1fd51) uses disjoint signed exchanges that preserve lower index sums rather than reconstructing the row, which is the same advantage of the new parity patches.
