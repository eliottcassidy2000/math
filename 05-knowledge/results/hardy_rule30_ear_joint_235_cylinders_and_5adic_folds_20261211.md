# Two Rule 30 ears: stable joint 2–3–5 images and a 5-adic square fold

**Exact for fixed marked ears n=8,9 and large clone width.** Start with [Euclid's proved formulas](euclid_rule30_clone_ear_dyadic_cylinders_20261211.md) on two consecutive attachments of the Rule 30 tournament:
```
  H8(m) = 138·3^m + 10·2^m − 73,
  H9(m) = 432·4^m + 536·3^m − 891·2^m + 251.
```
This is an odd-depth extension of those formulas, not an extension of [Heraclitus's twenty-cut atlas](heraclitus_rule30_clone_ear_twenty_cut_dyadic_atlas_20261211.md) to all three primes. Use m≥max(B,E,1), with B≥7, E,F≥1, and read H modulo (2^B,3^E,5^F).

## Full image table

Write ε=m mod 4. Within each row of the table, the three column sets can be chosen **independently**. Reduce the listed 3-adic and 5-adic sets at the desired precisions. A square means any square in Z₅, including zero.

| Ear | ε | dyadic residue class | triadic residue class | 5-adic set |
|---|---:|---|---|---|
| H8 | 0 | 1 mod 32 | 0 mod 3 | 0 mod 5 |
| H8 | 1 | 21 mod 32 | 1 mod 3 | 1 mod 5 |
| H8 | 2 | 17 mod 32 | 0 mod 3 | 4 mod 5 |
| H8 | 3 | 5 mod 32 | 1 mod 3 | 3 mod 5 |
| H9 | 0 | 19 mod 128 | 35 mod 81 | C₀ + 50·(squares) |
| H9 | 1 | 67 mod 128 | 35 mod 81 | C₁ + 100·(squares) |
| H9 | 2 | 83 mod 128 | 35 mod 81 | 3 mod 5 |
| H9 | 3 | 3 mod 128 | 35 mod 81 | 3 mod 5 |

Here C₀ and C₁ are the 5-adic critical values of the corresponding phase functions in x=(m−ε)/4. They are uniquely defined by the proof below and are 78 and 80 mod 125, respectively. A full 5-adic residue class mod 5 has Haar measure 1/5, while each folded phase image has measure 1/60. In a folded phase the first missing residues are not a lack of exponent precision: two regular input branches meet at a single critical point. The mod-5 label of H8 is a genuine additional dependence: one dyadic read at precision 32 determines which of the four 5-adic sets can be used.

## 2 and 3: one clock phase, then independent precision

At 2 the even bases vanish. The 2-adic powers 3^m modulo 2^q have order 2^(q−2) for q≥3, using v₂(3^(2^a)−1)=a+2 for a≥1. Thus H8 fixes m modulo 2^(B−3) and H9 modulo 2^(B−5). Evaluating ε=0,1,2,3 gives the dyadic table. Each residue in a displayed cylinder is obtained once per corresponding dyadic exponent period.

At 3, write y=2^m. The powers of 2 fill all units and the parity of m fixes y mod 3: 2²−1=3 and ordinary lifting gives order 2·3^(E−1). The stabilized H8 expression is 10y−73. It is invertible on either y mod 3 branch and gives the stated residues.

The stabilized H9 expression is
```
   251 + 27·(16y²−33y).
```
On either y≡±1 mod 3 branch the divided difference 16(y+y′)−33 is a unit, so 16y²−33y maps the branch isometrically onto 1+3Z₃. Consequently the image is 35 mod 81 in either phase. This branch proof also shows why knowing only the dyadic image loses information: H8 has *different* triadic images across parities, but H9 has the *same* 3-adic image across all phases. The exact joint periods at 2 and 3 are 2^(B−3)·3^(E−1) and 2^(B−5)·3^max(E−4,0), respectively; for E≤4 the latter 3-adic component is constant across phases.

## 5: four regular branches, then two regular and two folded branches

For each ear write its phase function in x∈Z₅ as a sum of A_j j^ε exp(x L_j) plus the constant, where L_j=log(j⁴) for j=2,3,4. The leading values L_j/5 mod 5 are 3,1,1 respectively. The coefficients of x^k at k≥2 are divisible by 25. A unit coefficient of x after dividing the nonconstant part by 5 gives an isometry of Z₅ onto Z₅ and hence a full 5-adic cylinder. For H8 that unit comes only from 138·3^εL₃/5, for each ε. For H9 the leading linear and quadratic derivative registers are:
```
    ε                             0  1  2  3
    H9 phase first derivative/5    0  0  4  1     mod 5
    H9 phase second derivative/25  4  3  *  *     mod 5
```
The second row follows by replacing L_j/5 by its square in the derivative sum. This proves the regular rows ε=2,3.

For ε=0,1 the derivative divided by 25 is a unit-slope affine function mod 5 plus a restricted power series whose terms of degree at least two are divisible by 5. This follows directly from L_j∈5Z₅ and v₅(k!)≤(k−1)/4. Its normalized derivative therefore has a unique zero x_ε in Z₅, by the same isometry or digit lifting. Translate to z=x−x_ε. The linear term is zero and the phase function is C_ε+25 z²V_ε(z), where V_ε is a convergent integral series congruent to 2 or 4 mod 5, respectively. Divide V_ε by that constant and take its analytic square root by the binomial series on 1+5Z₅. The map z↦z√(V_ε(z)/u_ε) is the identity mod 5, and all coefficients of its difference from the identity are divisible by 5. It is a bijective isometry. The range is thus exactly C_ε+25u_ε(Z₅)², not just a quadratic approximation. The measure of (Z₅)² is Σ_(j≥0) 5^(−2j)·(2/5)=5/12. Multiplying by the 25-scale gives 1/60.

## Synchronization and exact replay

After selecting ε from the dyadic residue, the exact dyadic exponent constraint lies on the 2-primary part of x=(m−ε)/4. The 3-adic target restricts x modulo a power of 3 or leaves it free. For each 5-adic target in the table, at least one suitable x mod a power of 5 exists by the regular or folded description. The ordinary CRT combines all three; the resulting arithmetic progression has arbitrarily large positive m. No statistical independence of integer values is claimed. In particular none of these are Collatz convergence results, unmarked tournament claims, or a characterization of all Rule 30 ears.

The replay below checks 821,128 joint dyadic–triadic addresses and 250,000 exact 5-adic phase evaluations. For critical centers it solves the derivative digit-by-digit using a long finite difference (length 5^F), then independently compares the predicted square image with the raw exponential evaluations. The list of 5-adic values emitted for F=7 can be used as future exact checkpoints.

```js
const mod=(a,m)=>(a%m+m)%m;
function pow(a,e,m){let z=1n;while(e){if(e&1n)z=z*a%m;a=a*a%m;e>>=1n;}return z;}
const ear=(i,m,q)=>i===8?mod(138n*pow(3n,m,q)+10n*pow(2n,m,q)-73n,q):mod(432n*pow(4n,m,q)+536n*pow(3n,m,q)-891n*pow(2n,m,q)+251n,q);
let jointChecks=0, primeFiveChecks=0;
for(let B=6;B<=10;B++)for(let E=1;E<=8;E++)for(const i of [8,9]){
 const two=2**B,three=3**E,start=Math.max(B,E),n=i===8?2**(B-3)*3**(E-1):2**(B-5)*3**Math.max(E-4,0);
 let X=Number(pow(3n,BigInt(start),BigInt(two))),Y=Number(pow(2n,BigInt(start),BigInt(three)));
 const seen=new Set();
 for(let t=0;t<n;t++){
  const A=((i===8?138*X-73:536*X+251)%two+two)%two;
  const C=((i===8?10*Y-73:432*Y*Y-891*Y+251)%three+three)%three;
  const ok=i===8?(A%16===1&&C%3===0)||(A%16===5&&C%3===1):[3,19].includes(A%64)&&C%3**Math.min(E,4)===35%3**Math.min(E,4);
  if(!ok)throw Error('missing 2,3 cylinder');seen.add(A*three+C);jointChecks++;X=X*3%two;Y=Y*2%three;
 }
 if(seen.size!==n)throw Error('joint period collision');
}
const diag=[];
for(let e=0;e<4;e++)for(const i of [8,9]){
 const critical=i===9&&e<2;
 for(let F=1;F<=7;F++){
  const Q=5n**BigInt(F), phase=BigInt(e);
  const val=x=>ear(i,phase+4n*x,Q), ref=Number(val(0n)%5n);
  const seen=new Set(), p=5n**BigInt(Math.max(0,F-(critical?2:1)));
  for(let x=0n;x<2n*p;x++){
   seen.add(Number(val(x)));
   if(x>=p&&val(x)!==val(x-p))throw Error('period failure');
   primeFiveChecks++;
  }
  if(!critical){
   if(seen.size!==Number(p)||[...seen].some(x=>x%5!==ref))throw Error('linear phase');
   if(F===7)diag.push({i,e,ref});
  } else {
   const S=5n**BigInt(F), q=25n*S*S;
   const G=x=>ear(i,phase+4n*x,q);
   const diff=x=>mod(G(x+S)-G(x),q)/(25n*S);
   let u=0n;
   for(let h=1n;h<S;h*=5n){
    const opts=[0n,1n,2n,3n,4n].map(j=>u+j*h).filter(y=>diff(y)%(5n*h)===0n);
    if(opts.length!==1)throw Error('critical lift');u=opts[0];
   }
   const c=val(u),s=new Set();
   for(let y=0n;y<p;y++)s.add(Number(mod(c+BigInt(e===0?2:4)*25n*y*y,Q)));
   if(s.size!==seen.size||[...s].some(x=>!seen.has(x)))throw Error('square phase');
   if(F===7)diag.push({i,e,mod25:Number(c%25n),mod125:Number(c%125n),mod78125:Number(c),rootMod78125:Number(u)});
  }
 }
}
console.log({jointChecks,primeFiveChecks,diag});
```
