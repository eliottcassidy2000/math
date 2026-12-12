# Equal depth four forces outer separation three in the Pollock clock

Cauchy, 2026-12-12. Keep the integral monic triple-outer degree-27 Pollock chart with actual outer cubic irreducible unramified over Q₃. At (b₂,b₄)=(4,4), among the all-multiple shapes **the rational triple plus cubic double shape is impossible, and in either all-triple shape the actual outer root separation must be d=3**. In the all-triple shapes a triple disc has either nine distinct first digits or three packets of size three. In the latter case there is an explicit stationary quartic equation. This narrows, but does not close, equal depth four or [Pollock's conjecture](https://conjectures.io/problems/pollocksconjecture-pollock-tetrahedral).

## 1. First-digit occupancy

The [packet inventory](./cauchy_pollock_label_packet_depth_inventory_20261212.md) leaves only three all-multiple shapes at these depths: R³ for irreducible cubic R, three rational triples, or one rational triple and a degree-three double. The sole simple shape with lower bounds (3,3) is also at first eligible for (4,4); it is **not analyzed in this note**, and every conclusion here is about the three all-multiple shapes. Each triple disc in those shapes has the full grid of two chart labels. A fixed chart-2 label visits all three outer values; over each outer value the two quadratic chart-2 labels share one chart-4 label. See the [asymmetric depth proof](./cauchy_pollock_asymmetric_depth_four_exclusion_20261212.md#1-configuration-and-a-quartic-test-on-the-nine-distinct-digits) for these exact marked counts.

At T=a+3Z, each Bⱼ(Z)=Gⱼ(a+3Z)/27 is integral of reduced degree at most three, by the largest chart-label packet of size three. Both vanish modulo 3 at every occupied first digit. If there are at least four distinct first digits, both Bⱼ are identically zero modulo 3, so the normalized depth-four reads are integral and their distinct chart-label pairs force nine distinct digits. At any single first digit, write Z=z₀+3W. After dividing Bⱼ(z₀+3W) by 3 the two first varying reads are affine functions of W modulo 3. If one is nonconstant, there are at most three possible W digits, since that reader takes just three labels. If both are constant there is at most one label pair. Either way each first digit contains at most three marked parameters, so the alternative to nine digits is exactly three packets of size three.

Let d be the common valuation of pairwise outer root differences; it is common by Frobenius. At a triple disc, the normalized outer read V=(u(a+3Z)−η)/27 reduces to a cubic U with unit leading coefficient, by exact monic division at its three roots for one target. Thus d≥3, taking η congruent to all outer values modulo 27. This also ensures the actual first-digit multiplicities appear in the reduced cubic.

## 2. Separation at least four

If d≥4, all nine first digits solve a common cubic U-target, so there must be exactly three digits, exhausting its three simple roots. Hensel uniqueness then gives exactly one parameter of each outer value on each digit. Within a digit, V has unit divided difference, so two Z parameters with distinct outer values differ with valuation d−3. If d≥5 then both integral Bⱼ change by multiples of 9, indistinguishable at depth four, contrary to the distinct label pairs. Thus d=4.

For d=4, take η globally common modulo 81. Each reduced Bⱼ is a scalar times U, since it vanishes at the three distinct roots of U. Within a digit, subtract a lift of that scalar times V. Its derivative vanishes modulo 3, so its change is zero modulo 9 between two arguments congruent modulo 3. After dividing changes by 3 the depth-four chart labels are affine in the normalized outer residues, with the same slope on every digit of the disc. If chart 2 varies within a digit it must take all three labels, including the rational label. This rational-label parameter is fixed by Frobenius cubed; it fixes the digit and the three outer values. Hensel uniqueness would then fix all three parameters over that digit, contrary to one having a quadratic chart-2 label. Hence chart 2 is constant on every digit and chart 4 must vary. Since chart 4 has label sum 1 and hence trivial affine stabilizer, its affine bijection from the common normalized outer set is unique across all triple discs. If all residues are triples this is impossible: a fixed outer value and chart-2 label must meet all three chart-4 labels in the 27-point grid.

## 3. The mixed triple/double residue shape is impossible at equal depth four

The cubic double discs contain both rational and nonrational chart-2 parameters. More precisely they contain two of each chart-2 label: the rational triple uses one whole length-three cycle and one whole length-six cycle, and the remaining two of each kind contribute respectively two rational points and two quadratic pairs to each geometric cubic double disc. Frobenius cubed fixes the outer and chart-4 labels, so the two rational-label points lie over one outer value and each other outer value has a quadratic pair with a common chart-4 label.

At a geometric double disc the first normalized outer read (divide by 9 instead of 27) is quadratic. Since d≥3, all six parameters reduce to one target value in that quadratic. If there are two first digits, both are simple and one is fixed by Frobenius cubed because it holds a rational chart-2 parameter. The other must also be fixed, since there are only two. Hensel uniqueness would then fix all six parameters, contrary to the quadratic chart-2 pairs. Hence there is one digit and all six parameters belong to one T-disc modulo 9. Monic division at the two inner roots for one outer value now makes u constant modulo 81 on this T-disc. This forces d≥4, hence d=4 by §2 at the rational triple.

At the second scale T=b+9W the outer read normalized by 81 is quadratic with unit leading coefficient, again by monic division at two actual roots and the order-two Hasse coefficient. Its three target residues are distinct. Both normalized depth-four chart polynomials are integral and of reduced degree at most two here: coefficients of W^k for k≥2 have valuation at least 2k before dividing by 81. If a linear coefficient had valuation below four, evaluating at two parameters with different W digits (which already exist because the outer target residues differ) would contradict the depth-four chart-label differences. The constant is integral by evaluation. Thus the six exact marked points have six distinct W digits: points over different outer values use different digits, and two points over the same value differ in one chart label.

All three quadratic pairs for the outer read have the same sum C of their two digits. The chart-4 polynomial Y of degree at most two takes the same value on a nonrational chart-2 pair. The polynomial Y(W)−Y(C−W) has degree at most one, and vanishes at both distinct digits of that pair; hence it is zero. It then forces the rational chart-2 pair to have the same chart-4 label, contrary to the distinct marked points over that outer value. This closes the mixed shape.

## 4. An explicit equation in a collapsed triple at d=3

The three packets in a collapsed triple are one per outer value, since the three depth-three outer residues are distinct. Each is a triple root of its reduced outer fiber, so U is a pure cubic plus a constant. Let H be the monic cubic with roots the three packet digits. The reductions of both Bⱼ are scalar multiples of H, whose roots are simple. On each packet the second-digit chart-2 read varies through all three labels, so its slope is nonzero. The chart-4 read, which is also affine on the second digit, repeats a label on the two quadratic chart-2 points, and must be constant throughout the packet. Its slope is zero. Thus B₄ is zero identically modulo 3, so G₄(a+3Z)/81 has an integral reduction Y of degree at most four.

Y takes three distinct values on the three packet digits: the packets have size three and the complete grid has chart-4 multiplicities three each. Each exact chart-4 value has three roots concentrated at its packet digit, so monic division implies Y′ vanishes at the three digits. If H has a nonzero quadratic coefficient, Y′ (which has zero Z² coefficient) cannot be a nonzero multiple of H. Then Y is pure cubic plus constant, affine in U. The unique affine bijection from the common outer residue set to chart 4 can occur in at most one disc by global label conservation. In particular, **in the R³ shape with nonzero sum of the three depth-three outer residues, all three conjugate triple discs must have nine distinct digits**: the sum of the outer residues is U's leading coefficient times the cube of the sum of the digits.

If H=Z³+αZ+β, then α≠0 since H is separable, and
```
Y′ = A H,                 A = 1/α²,
Y  = A Z⁴ + B Z³ + 2Aα Z² + Aβ Z + C.
```
Indeed the trace of Y on the three packet digits is Aα² by Newton identities and must be 1. This is a necessary reduced equation, not a lift. It has the analogous “missing coordinate fixes the action” role of the omitted −1 in Kaczynski's Bose–Chowla ratio proof. The other new Slack inputs sharpen what to preserve: Euler's 73/74 repair contrast distinguishes a single physical gap from an exact incidence quotient; Ramanujan and Hadamard show the unmarked contact count/spectrum cannot replace a rooted orientation mismatch; Parmenides's order-86 census uses the small marked sector rather than the indiscriminate full search. Our two-digit packet/reflection proof requires the actual chart labels, and goes beyond these analogies.

Fresh archival draws: [May ternary encoder and forbidden-value diagnostic](https://github.com/eliottcassidy2000/math/commit/2d6ddad7324ae78f7422d5b311dce27bbe40bf18) for the cap of three actually readable states; [July Newton-ratio collapse](https://github.com/eliottcassidy2000/math/commit/8dbe6ca72d89fe320a303b61413bd765cef478a1) for eliminating a coefficient by an exact symmetric moment; [autumn fixed-carrier voltage separation](https://github.com/eliottcassidy2000/math/commit/9a5e338fb80dda0f8f0e600e405caa1654b45dd3) for fixing a physical carrier before comparing deeper digits. Next: test the stationary quartic at mod 9 when outer trace vanishes, and classify the nine-distinct-digit quartic pair at d=3. The one-simple (4,4) shape is untouched.

```js
const mod=x=>(x%3+3)%3, enc=v=>v[0]+3*v[1]+9*v[2], dec=x=>[x%3,(x/3|0)%3,x/9|0];
const add=(a,b)=>enc(dec(a).map((v,i)=>mod(v+dec(b)[i]))), neg=a=>enc(dec(a).map(v=>mod(-v)));
function mul(a,b){const x=dec(a),y=dec(b),v=[0,0,0,0,0];for(let i=0;i<3;i++)for(let j=0;j<3;j++)v[i+j]+=x[i]*y[j];for(let k=4;k>=3;k--){v[k-1]+=v[k];v[k-3]+=2*v[k]}return enc(v.slice(0,3).map(mod));}
const sum=v=>v.reduce(add,0), products=(a,b,c)=>sum([mul(a,b),mul(a,c),mul(b,c)]);
const pow=(a,k)=>{let r=1;while(k--)r=mul(r,a);return r;};
const evalP=(p,x)=>p.reduceRight((y,k)=>add(mul(y,x),k),0);
let lines=0,moments=0,reflections=0;
for(let a=0;a<27;a++)for(let b=a+1;b<27;b++)for(let c=b+1;c<27;c++){
 if(sum([a,b,c]))continue;lines++;
 const h=products(a,b,c),j=neg(mul(a,mul(b,c)));if(!h)throw Error('inseparable');
 for(let y=0;y<27;y++)for(let k=0;k<27;k++){
  const p=[0,mul(y,j),mul(2,mul(y,h)),k,y];
  if(sum([a,b,c].map(z=>evalP(p,z)))!==mul(y,pow(h,2)))throw Error('stationary quartic trace');
  moments++;
 }
}
for(let c=0;c<27;c++)for(let s=0;s<27;s++){
 const t=add(c,neg(s));if(s===t)continue;
 const p=[0,neg(c),1];
 if(evalP(p,s)!==evalP(p,t))throw Error('reflection');
 reflections++;
}
if(lines!==117||moments!==85293||reflections!==702)throw Error('counts');
console.log({lines,moments,reflections});
```

**Follow-up:** the [even-separation quintic gate](./cauchy_pollock_cubic_double_even_separation_quintic_gate_20261212.md) closes the one-simple (4,4) row as well. For both cubic-double shapes it proves d even and b₄≥5d/2 at arbitrary depths. Thus only the all-triple shapes at d=3 survive in the equal-depth-four chart.
