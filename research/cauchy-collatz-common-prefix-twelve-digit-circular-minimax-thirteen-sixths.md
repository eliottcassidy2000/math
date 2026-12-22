# Twelve-digit circular minimax policy: common Collatz prefixes cost at most (13h+66)/6

Dec 22, 2026. Extends [Euler's exact odd-table shortest prefix compiler](https://github.com/eliottcassidy2000/math/commit/065449975563eee16bb81035e7b5d1e64cb1ff8b) and its [sixteen-odd scan](https://github.com/eliottcassidy2000/math/commit/b275b5003c2d50873a15c191f99d664b926b1713). The earlier finite-block bound was (37/16)h+25/8. A new compatible minimax potential on the 12-ternary-digit table gives the universal upper bound **(13h+66)/6**, improving the asymptotic coefficient from 2.3125 to 2.16666..., and improving the prior 11-digit adversarial 11/5 slope as well. This is transport, not a uniform shrinking or no-drop compiler.

## Exact minimax operator and its linear-time odd-table evaluation

By negating addresses as needed, use the negative-magnitude inverse y -> (2^a y+1)/3, a>=1, and require the target remain prime to 3. At p=3^k, q=p/3, a legal action from a unit x determines the next address z=(2^a x+1)/3 mod q, with z a unit. The unknown extra ternary digit can give any z, z+q, z+2q. Let V be a nonnegative integer table on all units modulo p and define
```
B(z)=max(V(z),V(z+q),V(z+2q));
T(V)(x)=min_a [6a−13+B(z)]
```
where only legal unit-preserving actions are included. A fixed point of W=max(0,T(V)) gives T(V)<=V, which telescopes for every actual integer trajectory.

Rather than testing a finite action window, use the full circular doubling table Y_j=2^j mod p, j mod P=2p/3. The primitive-root property follows from v3(2^(2r)−1)=1+v3(r). For an odd j define z=((Y_j+1)/3) mod q. If z is a unit, set A_j=6j+B(z); otherwise A_j=infinity. Even j are infinity. The cost starting at Y_i is the minimum A_j−6i−13 over i<j<=i+P using A_(j+P)=A_j+6P. Any later action has a cheaper copy in the one-period window, so the circular minimum covers ALL actions. Initialize best = min_j A_j + 6P, then sweep i=P−1,...,0: output best−6i−13 and update best=min(best,A_i). Evaluate B once per eligible destination. This is the same order-preserving winding trick as Euler's finite-horizon scan but with an adversarial maximum over the actual three lifts BEFORE the minimum over columns. Storage and per-iteration work are O(3^k).

## Exact finite certificate at k=12

Starting at V=0 and iterating max(0,T(V)) stabilizes on iteration 670. The exact fixed table on 354,294 unit addresses modulo 531,441 has minimum 0, maximum 66, and V(2)=46. The replay below checks equality of every unit entry, not a floating limit. Thus each selected action obeys 6a−13+V(next)<=V(current) even for the worst fresh digit. Summing over h odd inverse blocks gives
```
L <= (13h+V(initial))/6 <= (13h+66)/6.
```
For the actual negative magnitude root 2 the constant improves to 46/6. The earlier 11-digit bound (11h+44)/5 remains useful for small h; the new uniform slope wins beyond h=66. Both signs obey the new bound by the exact address negation.

```js
const k=12,n=13,d=6,p=3**k,q=p/3,P=2*q;
let Y=new Int32Array(P),y=1;
for(let j=0;j<P;j++){Y[j]=y;y=2*y%p}
let Z=[],J=[];
for(let j=1;j<P;j+=2){let z=((Y[j]+1)/3)%q;if(z%3){Z.push(z);J.push(j)}}
let zs=new Int32Array(Z),js=new Int32Array(J);
let V=new Int32Array(p),W=new Int32Array(p),A=new Int32Array(P);A.fill(1e9);
function T(clip){
 let best=1e9;
 for(let i=0;i<zs.length;i++){
  let z=zs[i],j=js[i],v=Math.max(V[z],V[z+q],V[z+2*q])+j*d;
  A[j]=v;if(v<best)best=v;
 }
 best+=P*d;let changed=0,max=0,lo=1e9;
 for(let j=P-1;j>=0;j--){
  let y=Y[j],val=best-j*d-n;if(clip&&val<0)val=0;
  W[y]=val;if(val!==V[y])changed++;max=Math.max(max,val);lo=Math.min(lo,val);
  if(A[j]<best)best=A[j];
 }
 [V,W]=[W,V];return {changed,max,lo,root:V[2]};
}
let stat;for(let i=1;i<=670;i++){stat=T(true);
 if(i<670&&stat.changed===0)throw Error("earlier fixed point");
}
if(stat.changed!==0||stat.max!==66||stat.lo!==0||stat.root!==46)
 throw Error(JSON.stringify(stat));
console.log(stat);
```

## Actual common endpoints, not merely a reveal game

Let distinct positive endpoints on either signed rail be congruent modulo 3^(h+1) and coprime to 3. Choose the policy on ONE actual endpoint, using its 12-digit residue each time. The other endpoints need not have exactly the same 12-digit address when only a smaller number of common digits remains. That does not matter: after each common reverse block, differences are divided by 3 and multiplied by 2^a. Therefore at each of the h blocks the legality and final-unit property are identical for all endpoints. The shared word selected from the one representative is genuinely legal for all, with L bounded above as stated. If they are only congruent modulo 3^h, the same word stays legal and unit until the last block; the other endpoints need not preserve a final unit, exactly matching the ordinary transport requirement. Positivity of every reverse block on either magnitude rail is immediate for a valid positive input.

This yields an explicit named displacement bound, not an assumption of contraction:
```
|new difference| / |old difference| = 2^L/3^h
 <= 2^11 (2^(13/6)/3)^h.
```
It also supplies a simpler asymptotic upper estimate for first-spill ternary reserve budgets. The actual shortest fixed-address policy can only improve on this upper bound. A no-drop forward-prefix condition is distinct, as shown by the current clipped ballot table; no contraction is asserted here.

## Archive connections

- [Fixed Berggren inverse circle at 27](https://github.com/eliottcassidy2000/math/commit/a579ec3cc517e62d9434e9a25160ad2f9de0dbdf): the one-step deck translation on the ternary inverse circle is the named address structure underneath this complete 12-digit scan.
- [Sharp eight/nine/ten-digit adversarial rates and eleven-digit policy](https://github.com/eliottcassidy2000/math/blob/e7b1f9f31b3883a694ecaa4ecb9019243bbf80b3/research/collatz-negative-shadow-sharp-eight-nine-ten-digit-rates.md): the old finite action window and clipping construction supply the minimax mechanism. The new circular scan proves the bound without omitting any long action.
- [Ternary valuation conditioned first-spill budget](https://github.com/eliottcassidy2000/math/commit/04f8a28113b46040405e08baa3d7988814287065): the previous E(h) shadow-length charge can use the improved negative-root coefficient. This affects the affine width tariff, not whether an arbitrary orbit reaches such a first spill.
- [Euler's shortest shared prefix compiler](https://github.com/eliottcassidy2000/math/commit/065449975563eee16bb81035e7b5d1e64cb1ff8b): the local optimum is preserved by a cyclic full table sweep rather than a greedy first admissible offset.

The next target is a smaller certified asymptotic rate or a different height argument for actual first-hit joins. Collatz remains open.
