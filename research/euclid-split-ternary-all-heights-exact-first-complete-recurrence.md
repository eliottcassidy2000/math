# A guarded recurrence and the first donor-carry coupling in split ternary towers

For the minimal-field rotation at p=3,e=1 this gives an exact finite-state recurrence until the first explicitly flagged donor-carry interaction. It extends the [corrected early tables](https://github.com/eliottcassidy2000/math/blob/45a18891ebc8d994bd7792a3cdde2450c6e9861e/research/heraclitus-perfect-rotation-split-ternary-first-complete-rung-five.md) and [heights 8–13](https://github.com/eliottcassidy2000/math/blob/463e2e2b9e9fc2f75c78e7f3faaa93e7d8590ade/research/gauss-split-ternary-first-complete-heights-eight-through-thirteen.md). The recurrence works on small integer records; it does not enumerate huge finite groups.

## State and update

Keep the fixed complete J implicit. Its binary abelianization rank is three. At rung 3 the center is C₂^c×C_(3^r): (c,r)=(3,0) at T=1 and (4,T−2) otherwise. There are no affine blocks yet. Later a state also has at most one pending one-axis block B_(d,w), at most one pending preflip square F_(d,d), and banks of completed block types. For a completed type λ keep its orbit multiplicities P_λ[a] of size 2^a, with the Sylow 2-group in its natural action on each orbit. Distinguish:
* E_(3,w), with the four-dimensional nonsplit cocycle module on the 3-side;
* R_(d,w), the ordinary rectangular two-axis type, with unordered unequal dimensions;
* S_d, the completed square, with its axis swap already included.

Let ε_λ be one for S_d and zero otherwise. The current number of characters donating to the binary center is
```
w = 3 + Σ_(λ,a) P_λ[a]·(a+ε_λ).
```
Each orbit contributes a binary characters from its Sylow 2-permutation action, and additionally one per orbit if its base already has a tensor flip. Pending blocks are perfect, hence contribute none. Use the **current** state for w. On one ordinary Aut step:
1. Perform one parallel binary carry separately within each completed type (normalize its permutation group).
2. Deposit the old preflip square as a completed S_d. Complete the old one-axis block as E_(3,w) or R_(d,w) if appropriate; a square d=w≥4 instead becomes the next preflip F_(d,d). Deposits happen after the carry.
3. If c≥3, the binary center emits a new one-axis block B_(c,w). If c=1 there is no block: its Hom output is still central. Update (c,r) to `(1[r>0] + 1[c=1]·w, max(0,r−1))`.

Stop at the first state with c=r=0, no pending block, and every completed-type multiplicity at most one for each size. That is the first complete rung.

## Why it is ordinary Aut

The split center has intrinsic binary and ternary parts; their automorphism groups act as described. From rung 3 onward every noncentral block below has zero ternary abelianization, so the order-3 center receives no cross Hom. All binary inputs come from J and the completed banks. Normalizing a bank's permutation group acts trivially on its abelianization **up to permutation of equal orbit entries**, which matters only when it acts on Hom. On the live steps in this recurrence the action on these entries must in fact be checked before using the one-axis model; see the qualification below.

For the mathematical domain in which equal-orbit entries are not being exchanged on the same live binary-center step, the following gives the remaining checks. For d≥4 natural-module H¹(GL_d(2),F₂^d)=0 by the [elementary transvection argument](./euclid-split-ternary-t8-t9-exact-first-complete.md); at d=3 use the nonsplit cocycle module of the early calculation. A one-axis block gains the right basis changes. The rectangular block then is complete, while an ordinary square gains a final exchange of its two dimensions before it is complete. The d=3 case does not gain an axis flip even when w=3: the two natural constituents have different trivial-constituent content. In its next automorphism calculation, first restrict cocycles to the right GL_w factor; the class is invariant on the nonsplit left module, which has no fixed vectors. Then the cocycle can be killed on the right and is zero on the left. These are the same compatible-pair tests as in the finite tables.

**Simultaneous-motion qualification.** The integer update above is exact when the current carried bank acts trivially on the donor space during a live step. In general a swap of two equal orbit entries can permute their characters, so a simultaneous carry might instead produce a semidirect Hom module. Test each step with c>0: if some multiplicity P_λ[a]=2 and a+ε_λ>0, the two equal orbit entries have nonzero donor characters and the bare integer update may not be used without computing this action. Equal perfect singleton blocks have a+ε_λ=0 and do not cause a correction. Thus this is an exact all-height *algorithm with a detected coupling boundary*, not an assertion that the uncoupled scalar recurrence remains the ordinary tower past its first flagged transition.

For illustration, the unguarded output agrees with the established first thirteen heights. Only values before a flagged step are certified by this recurrence. The flags are the natural next target, not an after-the-fact caveat: they say exactly which repeated-factor motion can act on the live central Hom bank.

```js
const candidate = T=>{let c=T===1?3:4,r=Math.max(0,T-2),P={},B=null,F=null,g=3;function add(k){(P[k]??=[0])[0]++}
for(let z=0;z<2*T+100;z++,g++){if(c===0&&r===0&&!B&&!F&&Object.values(P).every(C=>C.every(x=>x<2)))return g;
let w=3;for(const [k,C] of Object.entries(P))for(let a=0;a<C.length;a++)w+=C[a]*(a+Number(k.startsWith("S")));
for(const [k,C] of Object.entries(P))P[k]=Array.from({length:C.length+1},(_,a)=>(C[a]??0)%2+Math.floor((C[a-1]??0)/2));
if(F!==null)add("S"+F);let nextF=null;if(B){let [d,b]=B;if(d===b&&d>=4)nextF=d;else add(d===3?`E3,${b}`:`R${Math.min(d,b)},${Math.max(d,b)}`)}F=nextF;B=c>=3?[c,w]:null;[c,r]=[+(r>0)+(c===1?w:0),Math.max(0,r-1)];}
};
```
