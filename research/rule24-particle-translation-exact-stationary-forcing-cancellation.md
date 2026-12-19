# Rule 24 cancels every Rule 150 lane direction by rigid particle motion

There is an exact elementary control for the [Rule 30 dyadic-block cancellation](https://github.com/eliottcassidy2000/math/blob/55eee898835a73a38f73900a8c6fce58e56ed28e/research/fermat-rule30-transparent-appends-full-forcing-span.md). For Rule 24 the *same* nonperiodic inherited clock can be exactly canceled even though the actual trajectories are simple translations. The proof needs only the live triples and a telescoping sum.

## All Rule 24 rows enter rigid translation within two steps

The only live triples are 011 and 100. Their two-letter suffixes, 11 and 00, are not prefixes of either, so after one update no adjacent live cells remain. On such a row 011 is impossible, and a particle at i survives, moved to i+1, iff there is no particle at i+2. Surviving particles have spacing at least three. On a row with that spacing every particle translates one site to the right and preserves its spacing. The time-two conclusion holds even for infinite configurations.

In particular {0} and {0,d}, d≥3, are in this translating class from the start. Both have center value 1 at time zero and 0 thereafter. In the moving wedge language this is a stronger explanation for this subfamily of the [one-zero-guard result](https://github.com/eliottcassidy2000/math/blob/a550f6666f8a3a0fe52625309e562ba263a1540a/research/rule24-one-zero-guard-gilbreath-quotient-control.md).

## Full-span cancellation for the same comparator, without nonlinear dynamics after the cut

Write X for translation one site to the right, L=1+X+X⁻¹ for Rule 150, and take a cut at any a≥0. The difference of these two true Rule 24 rows is E=X^(a+d). After h steps it is X^h E. In the decomposition using L, the actual source at relative time m is (X+L)X^m E=(1+X⁻¹)X^m E. Consequently the entire forced response after h steps is

    Σ_(m=0)^(h−1) L^(h−1−m)(X+L)X^m E = (X^h+L^h)E.

The identity telescopes in characteristic two. At site 0 the translated monomial never contributes, so the forcing cancels the inherited reading **at every time**, hence in every lane. In contrast, the natural linear part of Rule 24 is X itself: f(a,b,c)=a+ab+ac+bc. Its genuine quadratic part vanishes on spaced rows. Thus this example transfers the Rule 150 *comparison* and its valuation clock, not the actual mechanism of the quadratic source in Rule 30.

For power-of-two lane count q and dyadic block size B≥a+3+3q, vary d over 3 through 2q+2. The cut exponents cover all residues modulo 2q. The same stationary [lane map](https://github.com/eliottcassidy2000/math/blob/e0c6002c1e53f7201a529536c2057043eebffb6d/research/fermat-rule30-stationary-dyadic-forcing-clock.md) has rank q: its r-th functional reads residue q from L^r E, and replacing L by X+X⁻¹ is an invertible triangular change of basis exhibiting the q independent reflected-pair reads (including the singleton q). Hence every nonzero linear combination of lanes detects the inherited clock in at least one of these pairs, even though the actual difference is zero. For a=1,d=4,q=1,B=8, the cut difference is X^5 and the inherited block parity is exactly 1 when v₂(j+1) is even. So an inherited nonperiodic contribution plus full rank does not even distinguish rigid shift dynamics from the Rule 30 control. An argument for the prize needs an additional constraint tied to the actual Rule 30 source.

## Reproducible direct checks

```js
const one=1n<<1200n, cap=(one<<1201n)-1n;
const A=w=>(w<<1n)&cap;
const L=w=>(w^(w>>1n)^A(w))&cap;
const R=w=>{const a=A(w),b=w,c=w>>1n;return a^(a&b)^(a&c)^(b&c);};
const center=w=>+(Boolean(w&one));
let n=0;
for (const q of [1,2,4,8]) for(let a=0;a<=4;a++){
  let B=1;while(B<a+3+3*q)B*=2;
  for(let d=3;d<3+2*q;d++){
    let x=one,y=one^(one<<BigInt(d));
    for(let t=0;t<a;t++){x=R(x);y=R(y);}
    let old=x^y,fresh=0n,P;
    for(let j=0;j<12;j++){
      const O=Array(q).fill(0),F=O.slice();
      for(let t=0;t<B;t++){
        if(R(x)!==A(x)||R(y)!==A(y)||center(x^y))throw Error("traffic");
        O[t%q]^=center(old);F[t%q]^=center(fresh);
        [old,fresh,x,y]=[L(old),L(fresh)^R(x)^R(y)^L(x^y),R(x),R(y)];
      }
      if(!j)P=O;
      let m=j+1,v=0;while(m%2===0){v^=1;m/=2;}
      for(let r=0;r<q;r++){if(O[r]!==F[r]||O[r]!==((1^v)&P[r]))throw Error("lanes");n++;}
    }
  }
}
console.log(n); // 10200
```
