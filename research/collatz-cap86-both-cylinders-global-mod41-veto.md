# Modulo 41 closes cap 86 on every integral 5/13 orbit

The [all-word cap-86 scan](https://github.com/eliottcassidy2000/math/blob/53eee56445dbde11381d149c4245650ea533d1d0/research/collatz-first-71-cylinders-cap86-collision-groups-and-stationary-prime.md) left two pairs without the named-ray restriction. The prime **41** kills both across every integral 5/13 double-chord ray. The (86,85) pair needs only x≡2 mod 9, an original branch condition. The (73,86) pair needs no seed mark. There is no dyadic mark, high ternary read, or stationary prime 139 in this exclusion. Combined with the all-word scan, this rules out two square rivals through 86 on both named cylinders with both square chords. Ordinary joins and other cylinders are unaffected.

The [signed norm census](https://github.com/eliottcassidy2000/math/blob/23ba58b62f0c1c1f03eeb52ea952bdc3a5bbf2e8/research/fermat-collatz-first-thirteen-double-square-compatibility-graph.md) gives sixteen representatives for X²−125995Y²=−2281206375, with X=27875a and Y=80b. Use the [low-mark scan](https://github.com/eliottcassidy2000/math/blob/8c8aac39dda6f2171330c320598ee7ce7a00578e/research/ramanujan-collatz-73-all-orbits-low-marks-lock-prime-13.md) and read x from 113x=32(X/27875)²−85. All denominators are units at 41. The norm unit is the identity both modulo 41 and modulo 9·41.

| x mod 41 | (86,85) rivals mod 41 | (73,86) rivals mod 41 |
|---:|:---:|:---:|
| 20 | 30,24 | 18,12 |
| 25 | 20,5 | 32,13 |
| 28 | 14,10 | 24,30 |
| 38 | 35,13 | 11,32 |

Every row of the second pair has a nonsquare. The branch mark modulo 9 restricts x to 38 mod 41, killing the first pair. With only the mod-3 mark, 25 and 38 remain; the row at 25 has two squares. Thus mod 9 is sharp for this prime-only test with no dyadic mark.

Replay using scan and mod/inv from the low-mark note and the rival forms from the cap-86 census. This is a [same-address CRT cut](https://github.com/eliottcassidy2000/absolute-shtuka/blob/3ae21655ad12a79287af77a18982f6cda1638f56/sources/project11-raw-ferrers-residue-crt-splitting.md) on the full integral norm board, rather than a new scan of inverse words.

```js
const forms=[[["2417851639229258349412352","-14677902922454011607115463","6461081889226673298932241"],["4722366482869645213696","-60813240255173254184093","26588814358957503287787"]],[["295147905179352825856","-295902561189381223373","328256967394537077627"],["9444732965739290427392","-223820681666692910838367","79766443076872509863361"]]];
const Z=[1n,3n,9n].map(q=>scan(41n,q,1n,false));
if(JSON.stringify(Z)!=="[[[20,25,28,38],16,[1]],[[25,38],8,[1]],[[38],4,[1]]]")throw Error("phase");
const square=new Set(Array.from({length:41},(_,i)=>BigInt(i*i%41)));
function at([a,b,d],x){
 [a,b,d]=[a,b,d].map(BigInt);return mod((a*BigInt(x)+b)*inv(d,41n),41n);
}
const R=Z[0][0].map(x=>forms.map(F=>F.map(t=>Number(at(t,x)))));
if(JSON.stringify(R)!=="[[[30,24],[18,12]],[[20,5],[32,13]],[[14,10],[24,30]],[[35,13],[11,32]]]")throw Error("endpoint");
const good=(F,X)=>X.filter(x=>F.every(t=>square.has(at(t,x))));
if(good(forms[1],Z[0][0]).length||good(forms[0],Z[2][0]).length||String(good(forms[0],Z[1][0]))!=="25")throw Error("veto");
```
