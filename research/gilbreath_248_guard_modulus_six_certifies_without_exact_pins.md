# Six residues certify the combined 248-gap guard without forcing all pins

Use [the combined envelope](https://github.com/eliottcassidy2000/math/blob/74f8cc3e64fa3a05bb5c98dd1fe438aa1a4079ec/research/gilbreath_248_guard_combined_envelope_additive_price_20261215.md) and [Neményi's sharp modulus-eight mark detector](https://github.com/eliottcassidy2000/math/blob/4dd5839f37ddc9de1d22ab9259ce843806ebd827/research/nemenyi_gilbreath_248_combined_envelope_one_weighted_certificate.md). For the guard rather than the three exact pins, the least modular alphabet is **six** for a test accepting the actual residue of one integer linear read. The distinction matters: some departures from the named middle height are safe.

Use the contiguous interval [16,98], weights 1 at +16 and +98, 3 at +41, and 6 at all other sites. Subtract the reading from the actual reference, divide by four, and retain the residue modulo 6. This gives
```
a + f + 3d  (mod 6)
```
where a,f are the respective 0/1 deficits at +16,+98, and d=0,…,5 is the deficit at +41. Zero says a=f=0 and d even. In particular it accepts middle heights 22, 14 and 6, rather than requiring 22 itself. The raw weighted answer is not a six-symbol report: its divided, signed alphabet has 492 consecutive values from −197 to 294 (with `candidate−reference` sign).

## Why that larger acceptance fibre is safe

Use the exact combined-envelope decision diagram in the cited guard paper. Project its failure function existentially onto the six sites 16,17,40,41,42,98, in their increasing order. Write their nonnegative divided deficits as a,b,c,d,e,f. The projected failure function is exactly
```
(f=1) OR (a=b=1) OR (c∈{5,6} AND d=5 AND e=6).
```
This is a projection of the failures, not a claim that every completion with one of these tuples fails. For instance, if +16 and +98 are exact, every remaining possible failure forces +41 all the way down to 2. It cannot occur at an even deficit, so every completion accepted by the six-residue check passes the guard. The test also accepts all completions with the earlier three actual pins.

For an exact short replay, keep the functions in the combined-envelope note, and extend the return value of solve by `E,V,fail,choices,L,max` from its local scope. Run the unrestricted combined envelope once. Then the following verifies the projected failure table without enumerating the nuisance tape:
```js
const S=solve(x,L,H,D,up,true,[],wide);
const names=[16,17,40,41,42,98].map(i=>i-S.L);
let failures=0;
for(let a=0;a<2;a++)for(let b=0;b<2;b++)
for(let c=0;c<7;c++)for(let d=0;d<6;d++)for(let e=0;e<7;e++)for(let f=0;f<2;f++){
 const p=[a,b,c,d,e,f],cache=new Map();
 function bad(z){
  if(z<=S.max)return !!z;
  if(cache.has(z))return cache.get(z);
  const j=names.indexOf(S.V[z]);
  const r=j<0?S.E[z].some(bad):bad(S.E[z][p[j]]);
  cache.set(z,r);return r;
 }
 const expected=!!(f || a&&b || c>=5&&d===5&&e===6);
 if(bad(S.fail)!==expected)throw Error(p);
 failures+=expected;
}
if(failures!==1476)throw Error("projection count");
```

## No modular read with fewer residues can certify the actual row

This lower bound allows arbitrary integer coefficients, on any subset, and does **not** require annihilating all nuisance coefficients. Freeze all nuisance sites outside the six. If the satellite deficit f=1, its failed descent at +98 depends only on offsets at least +96, so all five earlier marked deficits can be varied without repairing it. In particular, at modulus 2,3 or 5, any nonzero coefficient of a deep site (+40,+41,+42) lets that one deficit run through a full residue cycle, creating a failure with the actual residue. Thus all three deep coefficients would have to vanish. But then the isolated deep failure (a,b,c,d,e,f)=(0,0,5,5,6,0) is invisible.

At modulus 4, the same satellite argument excludes any odd deep coefficient. If all deep coefficients vanish, the isolated deep failure is still invisible. Otherwise their possible contributions contain the subgroup {0,2}. With f=1 and a,b arbitrary, the sum of the satellite and shallow coefficients must always be odd, or a deep change can cancel it. Consequently both shallow coefficients are even. Now set a=b=1, f=0 and cancel their even sum with a deep change. The depth-235 failure for the simultaneous shallow drop is insensitive to all changes at +40,+41,+42: its witness ends at +32 (or +34). This yields an invisible failure again. Modulus one is trivial. The examples only vary heights within the supplied residue-preserving envelope.

This proves the exact **modulus** for one linear congruence check of the actual guard. It is not a maximum-weight lower bound for arbitrary exact (nonmodular) weighted sums. An exact answer can retain more than its residue, and an arbitrary failing-residue result does not decide the guard. No altered row is claimed to be prime-generated.
