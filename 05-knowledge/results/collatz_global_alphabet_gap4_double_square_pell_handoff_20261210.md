# Gap-four alphabet collisions are a double-square filter on the gap-two Pell orbit
December 10, 2026. This is a handoff following the [binomial alphabet theorem](collatz_global_amplitude_alphabet_binomial_ratio_three_pell_tetrahedral_20261210.md) and [gap-three exclusion](https://app.slack.com/archives/C0CR5PHT4LR/p1796886097518729). The older [Gold Pell half-step](https://github.com/eliottcassidy2000/math/commit/547abbaf83305360cabb922ccc857e4ae3045ed6) suggests keeping the same orbit and testing the lift, rather than treating each new gap as an unrelated curve. The [figurate norm selectors](https://github.com/eliottcassidy2000/math/commit/e79606633391fa84e5dff4f3d2aea9326f768c07) suggest retaining both lift conditions.

## Exact equivalence and the reflected controls

Put \(x=2(b-i)-3,\ y=2i+5\). The gap-four equation \(\binom{b}{i+4}=3\binom bi\) is exactly
\[
 (x^2-1)(x^2-9)=3(y^2-1)(y^2-9).
\]
The increasing-half restrictions \(i\ge1,\ i+4\le\lfloor b/2\rfloor\) become \(y\ge7,\ x-y\ge8\), with \(x,y\) odd. Complete each product by adding 16 and put \(X=(x^2-5)/4,\ Y=(y^2-5)/4\). This gives \(X^2-3Y^2=-2\) with \(X,Y\) positive odd, exactly the norm equation for gap two. Conversely decode \(x,y\) from \(4X+5,4Y+5\) being odd squares, and apply the stated inequalities; the inverse is \(b=(x+y)/2-1,\ i=(y-5)/2\). Thus the entire problem is to find a simultaneous square lift on
\[
 X_t+Y_t\sqrt3=(1+\sqrt3)(2+\sqrt3)^t,\quad t\ge0.
\]
The standard positive descent multiplies by \(2-\sqrt3\) and decreases \(Y\) until \((1,1)\), so no other branches are hidden.

At \(t=0,2,3\) both squares occur, with \((x,y)=(3,3),(9,7),(17,13)\), respectively. The latter two correspond to \((b,i)=(7,1),(14,4)\). They are **reflections** of the known adjacent and gap-two collisions across the center of the binomial row, not new increasing-half pairs: the upper indices 5 and 8 reflect to 2 and 6 respectively. This supplies two exact positive controls where a raw quartic solver would misreport a new collision unless it keeps the position inequality.

## Modular wheel and exact check, not a proof of absence

For moduli \(5,7,9,11,13,17,23,29,31,37,41\), require both \(4X_t+5,4Y_t+5\) to be squares modulo each modulus. The resulting wheel retains 308 residue classes modulo 110880. The only survivors up to \(t=1000\) are \(0,2,3,252,255,450\), and exact square tests reject the last three. The next residue exponent is 1154. The small exact replay below regenerates both statements. All congruence restrictions are necessary only: every finite wheel retains a progression through the reflected controls, and those congruence classes eventually satisfy the archimedean index inequalities. Thus adding more moduli is not, on its own, a proof.

The remaining exact target is to resolve the integral points of the quartic with the index inequalities, or equivalently resolve the simultaneous square test on the Pell orbit. The projective quartic is smooth: the critical values of \(F(x)=(x^2-1)(x^2-9)\) are \(9\) and \(-16\) and are disjoint from their threefold multiples, and the points at infinity of \(x^4-3y^4=0\) are smooth. It also has individual sign involutions in \(x,y\); quotienting by one gives an elliptic quartic, and imposing the other square lift is the extra condition. This is a different integral-point problem from the gap-three Thue–Mahler computation.

~~~js
const gcd=(a,b)=>b?gcd(b,a%b):a;
let period=1, keep=[0];
for(const q of [5,7,9,11,13,17,23,29,31,37,41]){
  const sq=new Set(Array.from({length:q},(_,i)=>i*i%q));
  let x=1,y=1,d=0;
  const ok=new Set();
  do {
    if(sq.has((4*x+5)%q)&&sq.has((4*y+5)%q)) ok.add(d);
    [x,y]=[(2*x+3*y)%q,(x+2*y)%q]; ++d;
  } while(x!==1||y!==1);
  const next=period*d/gcd(period,d);
  keep=keep.flatMap(r=>{
    const hits=[]; for(let t=r;t<next;t+=period) if(ok.has(t%d)) hits.push(t);
    return hits;
  });
  period=next;
}
keep.sort((a,b)=>a-b);
if(period!==110880||keep.length!==308||keep.slice(0,7).join()!=="0,2,3,252,255,450,1154")
  throw Error("wheel");
function square(n){
  let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));
  for(;;){ const y=(x+n/x)>>1n; if(y>=x) return x*x===n; x=y; }
}
let X=1n,Y=1n, actual=[];
for(let t=0;t<=1000;t++){
  if(square(4n*X+5n)&&square(4n*Y+5n)) actual.push(t);
  [X,Y]=[2n*X+3n*Y,X+2n*Y];
}
if(actual.join()!=="0,2,3") throw Error("square replay");
~~~
