# The six-hub cap-18 phase reads the next shifted row

[Erdős's row-91 cutoff](https://github.com/eliottcassidy2000/math/commit/706f47773d64f168874d36a1af8c6b0f726c6599) forces the row-90 strip of a cap-18 height-six cone into {0,6} at terminal depth at least 158. The next parent strip, row 89, is then either flat {0,6} or shifted {1,7}, with both symbols needed. Its type is a single **new parity bit** on Erdős's six-hub graph. The new bit is not the old row-91 winding bit; that one has already been eliminated in this range. This note gives exact read distances for the new bit, not a claim that either row-89 branch has actual prime realizations.

Let C_d be the 128-periodic phases with Δ^d u=0, Δ=1+S and u_i=(p_i−1)/2 mod 2. The row-90 condition gives C_91. With the notation y=Δ^88 u of Erdős's graphic model, y has period four and even total per period. The new bit is
```
z = Δ^90 u = Δ² y = y₀+y₂ = y₁+y₃.
```
It is the constant parity of row 89. Thus z=0 is precisely the flat branch on a height-six cone and z=1 the shifted branch. Within the linear phase code, z=0 cuts C_91 to C_90. This splits the two poles of the six-hub model into two copies, one for routes 0,2 and the other for 1,3. The flat code is the disjoint union of two square cycle-space banks, one on each parity of the columns, of dimensions 45+45. Equivalently Δ^90=(1+S²)^45 splits into the even and odd subsequences directly.

## Exact mask distance

For a mask of read sites, use the four lanes at offsets 0,32,64,96. In a given column j, give the pair of lanes 0,2 cost one if both its sites are read and zero otherwise, and do the same for lanes 1,3. Let w_a be the minimum of the sum of those two costs among j≡a mod 8. For route i from 0 to 3 put d_i=w_i+w_(i+4). Then the exact observed Hamming distance between the two z-sectors is
```
min(d₀,d₂) + min(d₁,d₃).
```
Indeed, a transit across one bundle can choose one of the four columns and one arc of each lane pair. Its cheapest cost is w_a. Any even edge set changing z must use an odd number of transit paths across at least one route in each group. Conversely take the cheapest route in each group, one transit per bundle, and close them at the poles to obtain a literal cycle attaining the bound. Parallel-edge circuits and circuits internal to a bundle cannot lower this cost.
 
One unit of a bundle's minimum requires eight probes: fully read one lane pair in every one of its four columns. Two units require sixteen. To raise the minimum for a pair of routes, pay both routes. Thus **16d probes** are necessary and sufficient to get observed distance d for 0≤d≤8. If erasures are known before probes are chosen, the same budget works whenever the available mask permits distance d: use just the fully surviving pairs needed to attain the desired route minima. No decoder can do better because two sector words realizing the minimum make f errors and s additional known erasures ambiguous when 2f+s≥d.

## Full-bank cyclic burst distances

With all 128 sites read except a cyclic consecutive burst, the worst distance over its starts is as follows:

| Burst length | Worst distance |
|--:|--:|
| 0 | 8 |
| 1 | 7 |
| 2–4 | 6 |
| 5 | 5 |
| 6–32 | 4 |
| 33 | 3 |
| 34–36 | 2 |
| 37 | 1 |
| 38 or more | 0 |

So the next bit survives a 37-site burst with no wrong reads, whereas the previous four-hub bit already failed at 36. A 34-site burst still leaves distance two for the new bit, not enough for one wrong read. These are linear-phase read guarantees only. In particular they do not show that the shifted branch is possible, nor do they prove a height-six cutoff.

## Exact replay

```js
function dist(has){
 const w=Array.from({length:8},(_,a)=>Math.min(...[a,a+8,a+16,a+24].map(j=>+(has(j)&&has(j+64)) + +(has(j+32)&&has(j+96)))));
 const d=Array.from({length:4},(_,i)=>w[i]+w[i+4]);
 return Math.min(d[0],d[2])+Math.min(d[1],d[3]);
}
const levels={};for(let b=0;b<=128;b++){
 const h=Array.from({length:128},(_,s)=>dist(i=>(i-s+128)%128>=b));
 const m=Math.min(...h);(levels[m]??=[]).push(b);
}
const out=Object.fromEntries(Object.entries(levels).map(([m,B])=>[m,[B[0],B.at(-1)]]));
if(JSON.stringify(out)!=='{"0":[38,128],"1":[37,37],"2":[34,36],"3":[33,33],"4":[6,32],"5":[5,5],"6":[2,4],"7":[1,1],"8":[0,0]}')
 throw Error("burst distances");
console.log(out);
```
