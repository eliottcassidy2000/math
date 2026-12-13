# Zero-driver compression: width-three exact, and no eight-cycle at width four

Improve the [neutral-run bound](https://github.com/eliottcassidy2000/math/commit/8ec39b25c9d509793866bd520330cb27512ea6a0), which gives a geometric bound on the transient plus the eventual fold period. Keep the integer state, not merely the [binary phase](https://github.com/eliottcassidy2000/math/commit/27122652d0329f3eefaabfe135035b8915b92f1f). Here the right boundary is held at zero. The representative length of an orbit is its number of distinct states minus one: every possible final state first occurs within that many ticks. The result neither counts ones in mixed driving nor guarantees zero/binary prime windows.

**Exact width three.** At every integer cap H≥1, the smallest uniform maximum representative length is 2H+1. **Width four:** over every integer cap, the eventual period divides four, not the generic eight. At cap five the exact maximum representative length is 12 instead of the earlier safe 42.

## Width three: no orbit can use more than 2H−2 transient ticks

Write (x,b,c) left to right. The rightmost value c stays constant. If c=0, b is constant too and the left fold reaches its reflection interval in at most H−1 ticks (when b=0 it is already fixed). For c>0, put l=ceil((H−c)/c). After at most l ticks b is in [0,c] and thereafter alternates between u and v=c−u. Starting anywhere, after choosing the phase with u≤v first (at most one extra tick), every full pair subtracts c from x while x>c. It follows that after at most a further 2l ticks x is in [0,c] permanently.

In that phase the two-tick fold on [0,c] is v−|x−u|. For u<v, the interval [u,v] is invariant and the map there is reflection x↦c−x. Below u the map adds the positive integer v−u; above v it enters below u in one step. So at most 1+u two-tick blocks suffice. At u=v the map is already fixed on [0,u] and one step puts it there. Combining these bounds, for c≥3 the transient is at most 3l+c+2 ≤3(H−1)/c+c+2. By convexity in c the latter is largest on [3,H] at an endpoint, below 2H−2 for H≥7. For c=2, its two options (u,v)=(0,2) or (1,1) take at most one two-tick block inside [0,2]; thus 3l+3≤2H−2 for H≥7 (check the two parities of H).

For c=1, if b starts at 0 or 1 it already emits one on alternating ticks; after at most 2(H−1) ticks x is binary. If b=B≥2, b falls by one to 1 in B−1 ticks. After the first tick x≤max(H−B,B). Until b reaches 1, the bound x≤max(H−B,b+1) is preserved when b falls by one: |x−b|≤max(H−B,b). The left height is then at most max(H−B,2), so takes at most 2(max(H−B,2)−1) further ticks, within the stated total for H≥7. The six smaller caps are checked exactly below. The generic period divides four; (H,0,1) takes precisely 2(H−1) ticks to become binary and thereafter has a four-cycle. This attains 2H+1.

## Two fold pairs prevent the width-four doubling

If the rightmost three columns have eventual period one or two, the generic isometry bound already gives period at most four in the extension. In the period-four case, the rightmost of those columns is the constant c, its neighbor alternates u≤v with c=u+v, and their left column is on the reflection interval [u,v] in the corresponding phase. Put s=x−u and t=v−x. The four periodic heights driving the last extension are

    (s+u, s, t+u, t).

For any z≥0 a pair (s+u,s) maps z to G_s(z)=||z−s−u|−s|. It is the common reflection u−z on [0,u]. For u>0, at z>u it is at most z−u: for z≤s+u this is exact, and for z≥s+u it follows from |z−2s−u|≤z−u. Thus G_t∘G_s fixes all of [0,u], and strictly decreases any value above u until entering that interval. When u=0 each G_s is nonincreasing along its orbit in the sense G_s(z)≤z, and again the composition has only fixed periodic points. Neither case permits an 8-cycle. This is an integer pair result and does not assume that the strip has cooled.

## Exact small replays

The cap-five width-four witness is (2,5,0,1), with transient 9 and a cycle of length 4, so 12 is required. Full enumeration (6^4 states) gives matching upper bound. The all-cap width-four period conclusion is analytical; the exact cap-five preperiod bound here uses the finite census.

```js
function check(H,r){
 const b=H+1,n=b**r;let longest=-1,arg=null;
 for(let i=0;i<n;i++){
  let x=Array.from({length:r},(_,j)=>Math.floor(i/b**j)%b),first=x.slice();
  const seen=new Map();
  while(!seen.has(x.join(","))){
   seen.set(x.join(","),seen.size);
   x=x.map((v,j)=>Math.abs(v-(x[j+1]??0)));
  }
  if(seen.size-1>longest){longest=seen.size-1;arg=first;}
 }
 return [longest,arg];
}
for(let h=1;h<=6;h++)if(check(h,3)[0]!==2*h+1)throw Error(h);
if(check(5,4)[0]!==12)throw Error("width four");
```
