# Cap four is the sharp failure threshold for Euler-conditioned integer cooling

Every binary parity tape of length at least two has two positive half-gap lifts capped at four, differing at **only the first half-gap by two**, such that one cools and the other never cools. More exactly, if the inherited apex parity is even their apices are **0 and 2**; if odd their apices are **3 and 1**. These are all possible apices at cap four for the specified parity tape. Consequently [the cap-three Euler cooling theorem](https://github.com/eliottcassidy2000/math/blob/2e906401a071e40b20efa82dc1cf4051a2b96ff0/research/erdos-gilbreath-cap-three-alternating-run-cooling.md) is sharp as a height condition, and the cap-four failure holds for **every** full Euler parity shadow, not merely some tour. No claim is made that the lifts are consecutive prime gaps.

## A modulo-three boundary defect

Encode each odd half-gap by 1 and each even half-gap by 4. All the entries are 1 modulo 3. Every first-difference cell is therefore 0 or 3, and the same is true of every subsequent row. The uniform lift has apex 0 or 3 as dictated by its parity.

Now edit the first entry only: replace 1 by 3 or 4 by 2, preserving its parity and the cap. The unchanged suffix has first-difference rows divisible by 3. The first cell of the edited first-difference row is nonzero modulo 3, and at each step the affected leftmost cell is the absolute difference between the previous leftmost cell and a multiple of 3. Thus the residue, up to sign, is nonzero forever. The apex is neither 0 nor 3. It has the original parity, since absolute difference reduces to XOR modulo 2. The first difference for any lift of cap four is at most three, and no later row can increase that maximum. This supplies the other possible apex. A row is eventually binary in this finite triangle iff its apex is binary, since the binary alphabet is preserved and the apex is itself a row.

For the eight-lane full tour, the parity of the 39-half-gap apex is even. If x_0,...,x_39 are the 40 color bits, the apex is the order-39 binary difference of x. The polynomial (1+T)^39=(1+T^32)(1+T+...+T^7) in characteristic two makes this the XOR of all eight endpoint comparisons. [The full Euler report code](https://github.com/eliottcassidy2000/math/blob/1647802ec6de000a417b488bc5701cd64509b08b/research/littlewood-gilbreath-near-euler-complement-and-first-prime-tours.md) repeats the opposite lanes, so that XOR vanishes. The 4-to-2 or 1-to-3 edit preserves every named label and its order. Magnitude two is the smallest possible nontrivial parity-preserving integer edit.

## Exact example and three scope checks

Take the parity shadow on the [consecutive-prime window starting at 75,340,501](https://github.com/eliottcassidy2000/abstract-structures/blob/1349ac43c38f2ac830d383192e160cf0876dd4b1/abstract-concepts/gilbreath-full-euler-hot-parity-lift.md). The 1/4 encoding below cools at depth 34. After changing only its first 4 to 2 the lift never reaches a binary row. The identical parity shadow still has 32 distinct labels.

* The [cap-three alternating-run theorem](https://github.com/eliottcassidy2000/math/blob/2e906401a071e40b20efa82dc1cf4051a2b96ff0/research/erdos-gilbreath-cap-three-alternating-run-cooling.md) bounds cooling by eight there. Its maximum-height rule cannot extend to cap four: the residue class {1,4} already carries both parity bits, and so the full shadow no longer prevents a long integer residue run.
* The [cap-31 wheel swap](https://github.com/eliottcassidy2000/math/blob/60209c7e9e4ef7bdab111ad6c3efeb50aa2e3f85/research/lagrange-gilbreath-euler-cap31-wheel-and-endpoint-swap.md) kept both endpoints, the actual half-gap multiset and a named wheel. This sharper cap bound does **not** also preserve those marks: it keeps only the complete parity tape, and the one-site edit changes the total gap.
* The [frozen-core endpoint chamber](https://github.com/eliottcassidy2000/math/blob/237df4fea0270e4601af550ce8c334c568f9afaa/research/weil-gilbreath-fixed-core-all-endpoint-cooling-chambers.md) motivates isolating a boundary trajectory rather than tracking a pooled height. Here the fixed suffix forces that trajectory to stay outside the multiples of three. This is not a recurrence at the prime-2 wall.

```js
const w=[2,4,4,1,1,1,4,1,1,1,1,1,1,4,1,1,4,1,4,4,4,4,4,1,1,1,1,1,1,1,1,4,4,1,4,4,1,4,4];
function classify(g) {
 let S=[0];for(const h of g)S.push(S.at(-1)^(h&1));
 function v(u){let z=0;for(let r=1;r<=4;r++)for(let m=8-r,j=m;;j=(j-1)&m){z^=((u>>((r+j)%8))&1)<<r;if(!j)break}return z}
 const L=Array.from({length:32},(_,j)=>{let u=0;for(let b=0;b<8;b++)u|=S[j+b]<<b;return v(u)|(S[j]^S[j+8])});
 let r=g.slice(),time=-1,apex;
 for(let d=0;r.length;d++){if(time<0&&r.every(x=>x<=1))time=d;apex=r[0];r=r.slice(1).map((x,j)=>Math.abs(x-r[j]))}
 return [new Set(L).size,time,apex,L];
}
const z=w.slice();z[0]=4;
const a=classify(w),b=classify(z);
if(a.slice(0,3).join()!=="32,-1,2"||b.slice(0,3).join()!=="32,34,0"||a[3].join()!==b[3].join())
 throw Error("cap-four replay");
```
