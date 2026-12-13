# A four-corner Pascal contradiction compresses the 45-site guard

**Proved.** Keep site 9 at literal 1 and keep the original caps 0/1 on sites 0 through 9. Release **all 35 suffix upper bounds to 3**. Then the two additional original-parity pins **{37,41}** still make the target binary. Moreover, as soon as the promotion budget is at least two, this is the **only** additional parity-pin set of size at most two that guarantees a binary target, even if pins are chosen anywhere in the tape. This improves the [three-pin frontier restricted to {32,39,40,41}](https://github.com/eliottcassidy2000/abstract-structures/commit/a174cd9e12a293876c26ec39ffc5c106c21099cd) by admitting one coordinate outside that palette.

## Analytic sufficiency: do not scan height promotions

Let the top parity tape be p, with Delta its one-sided binary difference. A hot apex is impossible if the last nonzero parity row has window length at least 36: in length 45 every interval of length at least 36 contains site 9, whose literal 1 kills its extreme-height product. This follows directly from the [cap-three polynomial](https://github.com/eliottcassidy2000/math/commit/9a52b512f075feb833733ab4338f4708ae21315d). A height-three apex is also excluded by the same literal 1 (extremal-alphabet rigidity). Thus hot implies Delta^35 p identically zero and hence Delta^36 p identically zero. But Lucas at 36=32+4 gives

    (Delta^36 p)_5 = p_5 XOR p_9 XOR p_37 XOR p_41 = 0 XOR 1 XOR 0 XOR 0 = 1.

Here p_5=0 is supplied by the original zero cap, and the other three values by the pins. The four corners are actual tape positions, not four independent summaries. No assumption on suffix caps other than <=3 is used.

**Transport rule.** In a length-n cap-three tape, fix literal 1 at j and set h=max(j,n-1-j). Every hot apex requires Delta^h p=0. Indeed every interval of length h+1 or more crosses j. Consequently any witnessed nonzero Delta^r p at a valid offset, for r>=h, vetoes the apex. If r is a sum of two distinct powers of two the test reads just the four rectangle corners. Row combinations allow other sparse dual certificates. This gives a constructive choice of new pins; the universally applicable condition is a marked literal 1, not merely an odd parity at j.

## Necessity and uniqueness: five directly replayed tapes

Reference parity: `010110000100010001000100110011111000100110010`. Original caps: `0,1,0,1,1,0,0,0,0,1,2,2,2,3,2,2,2,3,2,2,2,3,2,2,3,3,2,2,3,3,3,3,3,2,2,2,3,2,2,3,3,2,2,3,2`. Every witness below has apex 2, keeps site 9 at 1, and promotes at most two sites from cap 2 to 3. Additional parity pins can exclude it only by meeting its flip support.

| Flip support | Promoted cap sites | Integer witness |
|---|---|---|
| `32,37,40` | `37` | `010110000100030003000300330033330000330300032` |
| `3,4,12,37,39,43` | `12,37` | `010000000100330003000300330033333000330030000` |
| `1,12,36,41` | `12,41` | `000110000100330003000300330033333000000333030` |
| `1,4,41,44` | `41,44` | `000100000100030003000300330033333000300333033` |
| `3,11,32,33,39,40,41` | `33,41` | `010010000121030003000300330033330300300003032` |

There is no singleton meeting all five flip supports, and the only pair meeting them all is {37,41}. This small finite lower certificate is sufficient at every promotion budget >=2, because the five witnesses remain available. The analytic upper certificate is independent of the budget and needs no exhaustive verification. In particular the three named-guard choices are not minimal once the palette expands.

```js
const p="010110000100010001000100110011111000100110010", cap=[0,1,0,1,1,0,0,0,0,1,2,2,2,3,2,2,2,3,2,2,2,3,2,2,3,3,2,2,3,3,3,3,3,2,2,2,3,2,2,3,3,2,2,3,2];
const witness=[[[32,37,40],"010110000100030003000300330033330000330300032"],[[3,4,12,37,39,43],"010000000100330003000300330033333000330030000"],[[1,12,36,41],"000110000100330003000300330033333000000333030"],[[1,4,41,44],"000100000100030003000300330033333000300333033"],[[3,11,32,33,39,40,41],"010010000121030003000300330033330300300003032"]];
for(const [f,t] of witness) {
 const a=Array.from(t,Number), flips=a.flatMap((v,j)=>(v&1)!==+p[j]?[j]:[]);
 const over=a.flatMap((v,j)=>v>cap[j]?[j]:[]);
 if (String(flips)!==String(f)||a[9]!==1||over.length>2||
     over.some(j=>cap[j]!==2||a[j]!==3)) throw Error("wrong witness");
 for(let n=a.length;n>1;n--)for(let i=0;i<n-1;i++)a[i]=Math.abs(a[i]-a[i+1]);
 if(a[0]!==2)throw Error("not hot");
}
const hits=S=>witness.every(([f])=>S.some(i=>f.includes(i)));
const out=[];
for(let i=0;i<45;i++) {
 if(hits([i]))out.push([i]);
 for(let j=i+1;j<45;j++)if(hits([i,j]))out.push([i,j]);
}
if(JSON.stringify(out)!=="[[37,41]]")throw Error(JSON.stringify(out));
```

This is an exact guarded-cone result. It does not give the prime-wide entrance to the cap-three regime or an arbitrary-depth marked literal 1.
