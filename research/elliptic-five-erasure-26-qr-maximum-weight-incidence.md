# The maximum QR weight cuts the remaining 26-lane profiles

Complement [Gauss's quadratic seam](https://github.com/eliottcassidy2000/math/blob/8e1689b7c4a030a7fa5d951f765485d2e1440f28/research/gauss-elliptic-five-erasure-quadratic-seam.md). With five erasures, [26 or 27 lanes](https://github.com/eliottcassidy2000/math/blob/3f37f797bdaa36b54cb6737c2b959d66901da010/research/elliptic-nine-cm-five-erasures-26-29-bch-bracket.md) remain possible. At 26, this note excludes weight profiles (two sevens, zero eights, seven nines) and (one seven, three eights, five nines). It also removes the maximal-odd-load case from each profile with at least six nines.

## The named maximum-weight bound

Let Z be the XOR of all nine CM rows, and let O be its weight, the number of odd-load columns. For any named weight-nine support R, the length-17 outside projection is the unique [17,8,6] shortened extended QR code identified in [the optimal-code classification](https://www.mdpi.com/2227-7390/13/15/2491). Its weight enumerator is

    1 + 68 z^6 + 85 z^8 + 68 z^10 + 34 z^12.

Thus Z has at most 12 sites outside each nine-row and **O≤21**. At O=21, every nine-row lies wholly in the odd-load sites. The other five columns, being distinct nonzero even-load columns, must be different nonzero even subsets of the nonnine names. If there are only one, two or three nonnine names this supplies at most three possibilities, not five. Hence O=21 is impossible whenever at least six names weigh nine. In those profiles O≤20, or ≤19 when the incidence total is odd.

## Comparing with the incidence budget

Let a,b,c be the counts of weight-seven, eight and nine names. The incidence total is I=63+b+2c. For a column of degree d write e(d)=(d−2)(d−3)/2. Summing binom(d,2)=2d−3+e(d) gives the total pair incidences as 2I−78+E, with E=sum e(d). The outside tests bound the same total by 36+binom(b+c,2)+binom(c,2), so E is at most the difference. The number of odd-load columns satisfies

    O = I−52 − sum_columns [d−2−(d mod 2)] ≥ I−52−2E,

because d−2−(d mod 2)≤2e(d) for every positive integer degree.

- (a,b,c)=(1,3,5): I=76 and E≤0 give O≥24, impossible.
- (a,b,c)=(2,0,7): I=77 and E≤2 give O≥21, contradicting O≤19.
- (a,b,c)=(1,2,6): I=77 and E≤3 give O≥19, so O must equal 19. Equality forces E=3, all its excess spent on degree-four sites, and hence precisely 4 degree-two, 19 degree-three and 3 degree-four columns. Every pair also saturates its overlap bound.

For the last profile, equality in the estimate is literal: if d>4, or d=1, the pointwise inequality is strict; d=2,3 contribute no excess, and d=4 contributes one. These conclusions filter the 26-lane search, not prove the next optimum.

QR replay, extending the [16-site residual pivot representative](https://github.com/eliottcassidy2000/math/blob/ea3d602e67cbd3cd54fb3dffea2d0ef12dedc1aa/research/elliptic-four-erasure-23-qr-residual-pivot-orbits.md) by its parity bit:

```js
let C=[0];
for(let i=0;i<8;i++){let g=(313<<i)|(1<<16);C.push(...C.map(x=>x^g));}
let H={};for(let x of C){let w=0;for(;x;x&=x-1)w++;H[w]=(H[w]||0)+1;}
if(JSON.stringify(H)!=='{"0":1,"6":68,"8":85,"10":68,"12":34}')throw Error("weight census");
```

The [even-lane circuit](https://github.com/eliottcassidy2000/math/blob/ea7bc67db6ec328dde92c4ea4b8eb772dfca18db/research/euler-elliptic-five-erasure-even-lane-circuit.md) and the [all-five complement-selector argument](https://github.com/eliottcassidy2000/math/blob/1b75a0469595cfad578789cd2ac5296226d6348e/research/elliptic-nineteen-lane-all-five-no-singletons-excluded.md) both suggest carrying this global word. What is new here is its *upper* projected weight, not an additional lower-distance condition. This is an exact trace-bank restriction, not a statement about rational rank.
