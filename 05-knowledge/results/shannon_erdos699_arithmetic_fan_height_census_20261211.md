# Exact height census of bounded-surcharge arithmetic fans

Use [Euler's bounded-surcharge axial classification](https://app.slack.com/archives/C0CR5PHT4LR/p1797015231942149), with the endpoint details as in [Kaczynski's axial rigidity](https://github.com/eliottcassidy2000/math/commit/630cd2fc91da9b14cc96fc13489c7a42c3f3ca1b). Fix C>0 then a sufficiently large fixed integer m as in that classification. Let A_(m,C)(X) count row–column pairs X≤n<2X, 1≤j≤n/2 whose minimum budget to attain m+2 addresses is at most sqrt(2mn)+C.

For z=±b, b≥1, define the finite integer count
```
 W_z(C)=#{r in Z: L_z(r)<C or [r=0 and L_z(r)=C]},
 L_z(r)=max(r,|r+4z|)−r/2.
```
Then
```
 A_(m,C)(X) = (sqrt(2)−1) sqrt(X/(2m)) ·
     Σ_(b≥1) φ(b)/b [W_(-b)(C)+W_b(C)] + O_(m,C)(1).
```
For z=−b the strict inequality defining W is (8b−2C)/3<r<2C; for z=+b it is −(8b+2C)/3<r<2C−8b. In particular the finite coefficient sum is 2C²/ζ(2)+O(C log(2C)) as C→∞ (taking C fixed for the X-asymptotic, and m sufficiently large for that C).

## Arithmetic proof and the directional surcharge

In the horizontal full-row register, the tuples are n=q(2mq+r), j=h(2mq+r)−2, h z≡−1 mod q. The minimum integer budget is 2mq+max(r,|r+4z|). As q→∞, subtracting sqrt(2mn) gives
```
 L_z(r) + r²/(16mq) + O_(m,C)(q^−2).
```
The correction is strictly positive for r≠0 and exactly zero for r=0. This is why the definition of W includes just the r=0 boundary. The bounded-surcharge classification bounds r,z in terms of C. The invertible residue condition is precisely (q,b)=1; for each such q there is one h in 1..q−1. Each q contributes one half-row column, folding by j↔n−j when needed. There is no multiplicity from this folding: reflection exchanges horizontal and vertical, and a near-maximal fan has only one short axis up to sign. Equivalently the horizontal vector is the unique shortest primitive direction for the large m in the classification. The respective pairs (r,z) also cannot duplicate a column for large q: the primitive direction recovers q,h, the row recovers r, and the shear mod q recovers bounded z.

The q interval is [sqrt(X/(2m))+O_(m,C)(1),sqrt(2X/(2m))+O_(m,C)(1)], so its unit residues modulo b have density φ(b)/b and O_b(1) error. The finite coefficient follows. For the C-asymptotic the widths of the integer intervals are (8/3)(C−b)_+ and (8/3)(C−2b)_+ up to O(1) per relevant b. Summation by parts with Σ_(b≤x)φ(b)/b=x/ζ(2)+O(log(2x)) gives the stated C² term.

This also sharpens the limiting slope read. From hz+1=cq we have gcd(c,z)=1, since any common divisor divides 1. Thus the limiting *reduced* denominator is **exactly** b=|z|, not just a divisor of it. The horizontal column lies to the right of its limiting rational a/b for z<0 and to the left for z>0, since h/q=c/z−1/(qz) and j/n differs from h/q by −2/n. The best limiting surcharge is b from the right (r=2b) and 2b from the left (r=−4b); this is a statement in the marked horizontal full-row register before folding. For each fixed reduced slope a/b the congruence c q≡1 mod b gives one q class modulo b, so each admissible (r,z) there contributes (sqrt(2)−1)sqrt(X/(2m))/b+O_(m,C)(1). At b=1 the horizontal register uses the one-sided endpoint slopes 0 and 1, both of which fold to 0.

Neither the height counting result nor the slope cost supplies a prime witness for #699.

## Exact address replay

At m=32, C=3.3, q=50..75 the explicit families give 290 distinct folded columns. Literal reduced-address enumeration hits m+2 at the predicted budget and loses it one unit earlier in all 580 tests.

```javascript
// Execute as the body of a nullary function.
const gcd=(a,b)=>{while(b)[a,b]=[b,a%b];return a;};
const mod=(a,q)=>((a%q)+q)%q;
const m=32,C=3.3, seen=new Set();
let checks=0;
for(let z=-3;z<=3;z++)if(z)for(let r=-22;r<=12;r++){
 const s=Math.max(r,Math.abs(r+4*z)),L=s-r/2;if(L>=C)continue;
 for(let q=50;q<76;q++)if(gcd(q,Math.abs(z))===1){
  const K=2*m*q+r,n=q*K,B=2*m*q+s,h=Array.from({length:q-1},(_,i)=>i+1).find(i=>mod(i*z,q)===q-1);
  const j=Math.min(h*K-2,n-h*K+2), key=n+":"+j;
  if(seen.has(key))throw Error("duplicate");seen.add(key);
  for(let delta=0;delta<=1;delta++){
   const W=B-delta;let count=0;
   for(let a=1;2*a<=W;a++){
    const Z=W-2*a,lo=Math.max(0,Math.ceil((j*a-Z)/n)),hi=Math.min(a>>1,Math.floor((j*a+Z)/n));
    for(let c=lo;c<=hi;c++)if(gcd(c,a)===1)count++;
   }
   if((count===m+2)!==(delta===0))throw Error([z,r,q,n,j,B,delta,count]);checks++;
  }
 }
}
return {checks,fans:seen.size};
```
