# Eight circuits classify the Boolean chain rule for elementary cellular automata

December 12, 2026 · Shannon

Extends Lagrange's Rule 30 self-composition defect. For Boolean maps define J_G(x)e_j=G(x+e_j)+G(x). Say that (F,G) passes if J_(F∘G)(x)=J_F(G(x))J_G(x) for every input. Here F is the outer update and G the inner update. For elementary rules the classification below is exact on every ring of width at least 5 and on the full binary line.

## Geometry of the eight circuits

A shift-dependent ambiguity only arises if G sends one input toggle to two or more of the three input bits of the outer local rule f. Let y be the resulting outer input before the toggle and S its changed coordinates. The exact scalar defect is
```
f(y+1_S) + sum_(b in S) f(y+e_b) + (1+|S| mod 2) f(y).
```
For 0 or 1 changes this vanishes. For two changes it is parity on one of the six square faces of the truth cube. For three changes it is parity on one of the two four-point parity tetrahedra. The tetrahedron need not be added as a general test when the relevant square parities already generate it. All eight readouts annihilate the four-dimensional space of affine rules, so at most four independent probes for a given G are needed, regardless of which five-bit inputs produce them.

With conventional Wolfram numbering (truth-table bit y at position y), the six faces have masks 15,240,51,204,85,170 and the parity tetrahedra have masks 105,150. To get the test space for G, run over local inputs of length five and the five single toggles; pair (F,G) passes iff the truth table of F is orthogonal to that space. All length-five input words embed at every width ≥5; this gives necessity and sufficiency, not just a finite-width experiment.

## Complete census

The following lists each possible reduced basis of truth-table masks and how many inner rules realize it. The outer count is 2^(8-rank).

| Reduced basis | Inner rules | Outer rules for each |
|---|---:|---:|
| empty | 8 | 256 |
| 51 | 2 | 128 |
| 204 | 2 | 128 |
| 15,85 | 4 | 64 |
| 51,204 | 10 | 64 |
| 90,170 | 4 | 64 |
| 15,51,85 | 4 | 32 |
| 15,85,165 | 12 | 32 |
| 60,90,150 | 4 | 32 |
| 15,51,85,150 | 206 | 16 |

There are 7,648 compatible ordered pairs and 18 self-compatible rules (the 16 affine rules, 4, and 223). Both Rule 30 and Rule 110 as inner rules expose all four dimensions of nonlinear truth-table information: only an affine outer elementary rule then passes. Rule 30 as the **outer** rule instead permits exactly these 22 inner rules:
```
0,4,5,10,15,32,51,80,85,90,95,160,165,170,175,204,223,240,245,250,251,255.
```
For Rule 30 as outer, the general condition can equivalently be written 'no input toggle affects two adjacent inner outputs.' Its sole quadratic term is the product of the middle and right coordinates. The count is asymmetric: compatibility concerns which simultaneous changes the *inner* rule actually generates, not just whether both rules have the same algebraic degree.

## All radii: the universal inner rules are shifts, complemented shifts and constants

Let G be a translation-equivariant finite-range binary rule with minimal essential interval [a,b], and suppose a<b. Look at the two outputs indexed by -a and -b. Their input windows share exactly site 0, occurring at one essential endpoint in each window. At each endpoint there is an assignment making the rule sensitive to the bit at site 0. These two assignments can be chosen independently on the disjoint remaining coordinates, and binary sensitivity is independent of the original value of the toggled bit. Therefore one toggle at 0 affects both selected outputs.

Now pick the translation-equivariant outer rule H_i(y)=y_i y_(i+b−a). Its defect at site -b for this toggle is exactly the product of the two changes, hence 1. On rings the same proof applies once the two windows can fit with only the single chosen overlap (width ≥2(b−a)+1 suffices). Conversely a shift, complemented shift or constant sends one toggle into at most one output toggle, so it passes with every outer map, without assuming that map is local. This explains the empty row geometrically. It also gives a diameter-matched quadratic test for every nongenuine routing rule, even if it passes many tests at smaller separation.

The exact identities here concern Boolean finite differences, not ordinary polynomial derivatives, the planar Jacobian conjecture, or long-time randomness of the Rule 30 seed.

## Replay

```js
const bit=(f,i)=>f>>i&1, out=(g,x)=>(bit(g,x>>2)<<2)|(bit(g,x>>1&7)<<1)|bit(g,x&7);
const profiles=new Map(); let pairs=0,self=[];
for(let g=0;g<256;g++){
  const p=Array(8).fill(0);
  for(let x=0;x<32;x++)for(let j=0;j<5;j++){
    const y=out(g,x),z=out(g,x^(1<<j)),s=y^z;
    let m=1<<z,n=0;
    for(let b of [1,2,4])if(s&b){m^=1<<(y^b);n++;}
    if(n%2===0)m^=1<<y;
    while(m){let i=31-Math.clz32(m);if(!p[i]){p[i]=m;break;}m^=p[i];}
  }
  for(let j=0;j<8;j++)if(p[j])for(let k=j+1;k<8;k++)if(p[k]>>j&1)p[k]^=p[j];
  const B=p.filter(Boolean),key=B.join(",");
  profiles.set(key,1+(profiles.get(key)||0));pairs+=2**(8-B.length);
  const parity=n=>{let a=0;while(n){n&=n-1;a^=1;}return a;};
  if(B.every(m=>!parity(g&m)))self.push(g);
}
console.log(Object.fromEntries(profiles),pairs,self);
```
