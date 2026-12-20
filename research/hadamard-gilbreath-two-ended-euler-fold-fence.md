# A two-ended fold fence on the hot full-Euler prime seam

Start with [Littlewood's two genuine adjacent prime cuts](https://github.com/eliottcassidy2000/math/blob/551738f1659fcb9806286eb154a835cfae2b915b/research/littlewood-gilbreath-full-euler-cyclic-cut-hot-apex.md), at 441104233 and 441104249, and use his [endpoint fold lists](https://github.com/eliottcassidy2000/math/blob/b786cc5bca6c4ee6ec4b773546472c5b2156ab87/research/littlewood-gilbreath-euler-cut-extreme-fold-chamber.md). Keep the 38 shared interior half-gaps unchanged. Attach half-gaps x on the left and y on the right, allowing them to move independently.

**Two-ended gluing.** For any core W, let A(x) and B(y) denote the terminal values of xW and Wy. Then the terminal value of xWy is exactly |A(x)−B(y)|. Indeed, its final two cells are the terminal values of the two adjacent subtriangles. At the genuine endpoints x=y=8 the 40-gap union therefore has apex 12. This is an actual consecutive-prime window, not anchored at 2.

For integer interval controls I,J the attainable values are precisely an integer interval: its lower endpoint is the gap between A(I) and B(J), and its upper endpoint is the largest difference between their extreme points. These images have no holes because each fold |u−h| changes by exactly one between consecutive integer inputs, as does the composition. This avoids a quadratic search and cleanly separates exact independent boundary control from a shared or modularly pinned boundary.

* If 0≤x,y≤42, the entire terminal-value set is {11,12,13}, although left-only apex is always binary. The minimum independently allowed common cap for a binary apex is 52, first attained by x=1, y=52 (or any admissible odd x). For exact zero the minimum cap is 53, attained by x=y=53.
* With the left endpoint pinned to its actual value 8, the first right controls yielding an apex ≤1 and 0 are 53 and 54. With the right endpoint pinned to 8, the first left controls are 215 and 216. The late onsets on the left are sharp: at x≥204 its fold value is x−204.
* If controls must preserve the actual mod-60 endpoint residues, then x≡y≡8 modulo 30. The first cap allowing a binary or zero apex is 68: x=8,y=68 already works. For a linked parity-only control x=y, both first occur at 53.

The two-control statements are finite algebraic facts about this core: outside the actual parameter (8,8) they are synthetic and make no claims about new prime windows or about Gilbreath at 2. Unlike a parity-only read, the two-sided comparison retains both named integer heights. This is also why shifting the cyclic cut before gluing can change the answer.

```js
const {L,R} = {"L":[27,24,17,11,11,9,6,4,4,4,3,2,1,1,13,12,0,0,4,2,0,2,14,13,2,1,1,0,1,0,5,4,1,1,2,2,0,0],"R":[9,4,6,4,4,3,1,0,2,1,1,1,1,1,0,1,0,1,0,0,0,0,1,23,0,0,0,2,1,0,1,3,0,1,0,2,0,0]};
const f=(a,x)=>a.reduce((v,h)=>Math.abs(v-h),x);
const apex=(x,y)=>Math.abs(f(L,x)-f(R,y));
const assert=x=>{if(!x)throw Error("certificate mismatch")};
const first=(p)=>{for(let i=0;i<=300;i++)if(p(i))return i};
const outs=(cap)=>{let vals=new Set;for(let x=0;x<=cap;x++)for(let y=0;y<=cap;y++)vals.add(apex(x,y));return [...vals].sort((a,b)=>a-b).join()};
assert(apex(8,8)===12);
assert(outs(42)==="11,12,13");
assert(first(c=>outs(c).split(",").some(x=>+x<=1))===52);
assert(first(c=>outs(c).split(",").some(x=>+x===0))===53);
assert(first(x=>apex(x,8)<=1)===215 && first(x=>apex(x,8)===0)===216);
assert(first(y=>apex(8,y)<=1)===53 && first(y=>apex(8,y)===0)===54);
assert(first(x=>apex(x,x)<=1)===53 && apex(53,53)===0);
assert([8,38].every(x=>[8,38].every(y=>apex(x,y)>1))&&apex(8,68)===0);
```
