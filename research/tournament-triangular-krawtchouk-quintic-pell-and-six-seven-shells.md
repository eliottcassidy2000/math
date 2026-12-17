# Beyond the cubic Pell shells: degree-five and degree-six/seven tests on triangular tournament cubes

The [cubic comparison](https://github.com/eliottcassidy2000/math/blob/408682506e326e6cea2884fe11f1fd203d592d46/research/ramanujan-gilbreath-krawtchouk-chambers-and-triangular-pell-shells.md) gives two infinite Pell families on the marked tournament cube with m=binom(n−1,2) triangular. The higher degrees behave differently.

* At degree five, through **m ≤ 10^1000**, the only triangular dimensions with a noncentral integral shell zero are m=10 and m=36, at tournament orders 6 and 10. At m=10 the five canceled shells are {1,3,5,7,9}; at m=36 they are {14,18,22}, of which 18 is central. The computed bound is exact, not an all-height result.
* At degree six there is no canceled integral shell at any triangular m≥6. At degree seven there is no **noncentral** canceled shell at any triangular m≥7. These two assertions are all-height consequences of Stroeker and de Weger's published integral-point classifications.
* At any m≥5 the cubic and quintic stencils **never** cancel the same noncentral shell. This is unconditional and does not require triangularity.

The shell convention is that a fixed marked subset of r positions assigns each flip vector its Walsh sign; the sum of these signs on shell j is the coefficient of z^j in (1−z)^r(1+z)^(m−r). By binomial duality this coefficient vanishes exactly when K_r(j;m)=0, for binary Krawtchouk polynomials. The [tournament-space shell chart](https://github.com/eliottcassidy2000/math/blob/4f039623dce15b7c27a0931d7e8bc72a2dc9d3b7/07-reflections/krawtchouk-coordinates-of-tournament-space.md) provides the marked cube; the triangular-size condition is a separate arithmetic restriction. These conclusions apply to the alternating-row Gilbreath chambers, not arbitrary chambers, and do not establish anything at the prime-2 wall.

## Quintic: four Pell lanes, then two square tests

Write y=m−2j. From the generating function, the recurrence is (r+1)K_(r+1)=yK_r−(m−r+1)K_(r−1). In particular,

    120 K_5 = y [y^4−(10m−20)y²+15m²−50m+24].

For y≠0, y² must be 5m−10±s, where s²=10m²−50m+76. In particular s is an integer, since one y² is an integer. Set X=10m−25. Then

    X²−10s² = −135,    X ≡ 5 (mod 10).

Let U=19+6√10. Multiplication by U and its inverse preserves X≡5 mod 10. Reduce α=X+s√10 by a power of U to the interval [√135,U√135). As its conjugate is −135/α, the reduced X is nonnegative, s remains positive, and
s=(α+135/α)/(2√10)<(U+1)√135/(2√10)<73.
Checking even and odd integers s≤73 yields the four possible representatives (5,4), (15,6), (75,24), (145,46). Each satisfies the reduced interval; all positive-X solutions with the required congruence occur in their forward orbits. This checks completeness of the search at the Pell stage, rather than merely scanning possible shell indices.

On each lane, test whether 8m+1 is a square, the triangularity test, and then whether either 5m−10±s is a square of the right parity and at most m². This yields the stated count and roots. The additional triangular requirement alone leaves m=1275 as well, but neither branch is square. The remaining all-height problem is simultaneous square membership along these recurrences; the first triangular/Pell equation alone is equivalently the genus-one quartic 32s²=5u⁴−210u²+2637 with u=2n−3. A numerical cutoff does not prove that curve has no further relevant integral points.

```js
function sq(n){
  if(n<0n)return null;if(n<2n)return n;
  let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));
  for(;;){const z=(x+n/x)>>1n;if(z>=x)return x*x===n?x:null;x=z;}
}
let seeds=[],visited=0,tri=[];
for(let s=1n;s<=73n;s++){
  const X=sq(10n*s*s-135n);
  if(X!==null&&X%10n===5n)seeds.push([X,s]);
}
const limit=10n**1000n;
for(let [X,s] of seeds){
 while(X<=10n*limit-25n){
  visited++;const m=(X+25n)/10n;
  if(m>=5n&&sq(8n*m+1n)!==null){
   let roots=[];
   for(const b of [5n*m-10n-s,5n*m-10n+s]){
     const y=sq(b);if(y!==null&&y>0n&&y<=m&&y%2n===m%2n)roots.push(String(y));
   }
   tri.push([String(m),roots]);
  }
  [X,s]=[19n*X+60n*s,6n*X+19n*s];
 }
}
if(seeds.map(x=>x.join()).join(";")!=="5,4;15,6;75,24;145,46"||
visited!==2533||JSON.stringify(tri)!=='[["36",["8"]],["1275",[]],["10",["4","8"]]]')throw Error("orbit replay");
```

For the same-shell obstruction, a noncentral cubic zero satisfies y²=3m−2. Substitution into the bracket in the displayed K_5 formula gives exactly −6(m−1)(m−2), nonzero when m≥5. The two stencils therefore never share an off-center blind spot even when both have noncentral zeros (for example, in the unrestricted dimension m=10 the cubic has no noncentral integral zero, whereas the quintic has four).

## Degrees six and seven, no search cutoff

[Stroeker–de Weger, *Elliptic diophantine equations*, Theorems 7 and 8 and Tables 1 and 2](https://deweger.net/papers/%5B29%5DStdW-EllCubic-ActaArith%5B1999%5D.pdf) give complete integral-point lists for the two equations obtained by substituting y² or y²−1 in the residual polynomials. For degree six the permissible dimensions ≥6 with integer-shell zeros are {9,12,16,25,67,345}; none is triangular. For degree seven the table for the polynomial after removing y gives dimensions ≥7 equal to {9,14,17,22,1029}; again none is triangular. Reflection j↦m−j adds no dimension. The removed factor y does give exactly the one central shell at every even triangular m for r=7. This transfers the precise integral-point lists, not only their finiteness, to the old marked tournament shell chart.
