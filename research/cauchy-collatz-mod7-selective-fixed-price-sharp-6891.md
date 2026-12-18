# Sharp fixed-price coefficient on Euler's selective mod-7 lift

With the original prices (25,38), the exact coefficient of the square-mark count **in the selective relaxation** is 530+1/13:

    325 k + 494 h ≥ 6891 m.

This strengthens the same-price 530+1/20 from [Euler's mod-7 lift](https://github.com/eliottcassidy2000/math/blob/80636e93b264c30580ac500044fea1e78d0cec06/research/collatz-square-mark-mod7-breaks-the-530-face.md). It does not compare different price directions, and it does not exclude a Collatz period.

## Potential and sharpness witness

Use exactly the old 27-class graph, the integer potential d at base price 530, the same two auxiliary nodes, and the same three zero-slack ordered pairs where transport of the mod-7 residue is exact. For each edge u→v of the lift let w be its number of marks and s its integer old slack after putting d(u)−d(v) into its cost. Both auxiliary potentials are zero. Then s≥0, and w∈{0,1,2}.

A potential F satisfying F(v)≥F(u)+w−13s suffices: sum the inequalities around a closed walk to get 13·Σs≥Σw. Start all F at zero and perform monotone queue relaxation. The exact replay stabilizes with maximum F=19. Any discarded edge with s≥21 is automatically valid: F(u)+w−13s≤19+2−13·21<0≤F(v). Thus only the 189,729 retained lifted edges need to be stored, and the final scan verifies every one.

The bound is sharp for this exact relaxation. The following directed walk returns to its starting point (lift ID 7i+r, auxiliary reset ID 71029):

    71029 → 11042 → 10098 → 13244 → 17402 → 3773 → 8610 → 11620
          → 16422 → 63 → 35 → 33460 → 10234 → 15729 → 71029.

Its first edge carries no mark, the remaining 13 edges carry one each, and the final edge is the only one with positive old slack, exactly one. Every edge is separately checked. The reset is a wildcard transition of the relaxation, so this is not an actual Collatz path. Removing or refining that reset is necessary for progress at these prices within extensions that retain this entire walk, but changing the prices is a different option.

## Archive crosswalk

- [Congruence ownership and contradictory marked cycles](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/coherence-vs-cost/congruence-single-owner-implication-certificate.md) separates successful local tests from a global cycle witness. It suggested using an explicit closed walk as the upper certificate rather than reporting a precision-dependent solver optimum.
- [Guarded Fibonacci chord edits](https://github.com/eliottcassidy2000/math/commit/fff9930459e1c9ab223e63611e0635954f6c2209) keeps only a named local boundary during a larger update. Here the permitted three-transition carry is held fixed, so exactness refers to a clearly delimited graph rather than the entire arithmetic state.
- [Local arc changes versus reads](https://github.com/eliottcassidy2000/math/commit/9654fd82e2cd7ccfd5dd7f7b355672e414e33a9e) separates the primitive edits from their observable cost. Here the tight path of length 18 is not the price: one unit of positive slack can recur, and the exact repeatable budget is 13 marks.

## Reproducer

Use the definitions up through `const G=graph(24,[5,11,23]), d=chk(G,25,38,530);` and the base census assertion from [Euler's pinned replay](https://github.com/eliottcassidy2000/math/blob/80636e93b264c30580ac500044fea1e78d0cec06/research/collatz-square-mark-mod7-breaks-the-530-face.md), then replace its final lifted census with the code below. It prints `[71031,189729,19,1,13,151665]`.

```js
const V=7*G.N+2,A=V-2,B=V-1, J=Array.from({length:V},()=>[]), edge=[];
const pairs=new Set(["1442,1892","1892,1577","1577,1442"]),sq=new Set([0,1,2,4]); const add=(u,v,s,w)=>{if(s<0)throw Error([u,v,s,w]);if(s<=20){J[u].push([v,s,w]);edge.push([u,v,s,w]);}};
for(const [i,j,n,g,wrd] of G.E){const s=25*g+38*(n-g)-530+d[i]-d[j];if(s<0)throw Error("bad old potential");if(s>20)continue;
 if(s===0&&pairs.has(i+","+j)){for(let x=0;x<7;x++){let y=x;for(const e of wrd)y=(3*y+1)*[1,4,2][e%3]%7;if(sq.has((5*x+1)*4%7)&&sq.has((5*y+1)*4%7))add(7*i+x,7*j+y,s,1);}}
 else for(let x=0;x<7;x++)for(let y=0;y<7;y++)add(7*i+x,7*j+y,s,1);
}
for(let i=0;i<G.N;i++){const a=i<10120?2+2*Math.floor(i/1265):18+2*(i-10120);const g=Math.max(4,(24-a)/2),h=Math.max(24-g,a+g-1);const cap=25*g+38*h-530;
 for(let x=0;x<7;x++){add(7*i+x,A,d[i]+cap,1);if(i<1265)add(7*i+x,B,d[i]+318,2);add(A,7*i+x,-d[i],0);add(B,7*i+x,-d[i],0);}}

const cycle=[71029,11042,10098,13244,17402,3773,8610,11620,16422,
             63,35,33460,10234,15729,71029];
let S=0,W=0;
for(let i=1;i<cycle.length;i++){
 const s=(i===cycle.length-1?1:0), w=(i===1?0:1), a=cycle[i-1], b=cycle[i];
 if(!J[a].some(([v,x,y])=>v===b&&x===s&&y===w))throw Error("cycle edge");
 S+=s;W+=w;
}
const height=new Int32Array(V), queued=new Uint8Array(V).fill(1);
let todo=Array.from({length:V},(_,i)=>i);
for(let k=0;k<todo.length;k++){
 const u=todo[k];queued[u]=0;
 for(const [v,s,w] of J[u]){
   const t=height[u]+w-13*s;
   if(t<=height[v])continue;
   if(t>19)throw Error("height exceeds certificate");
   height[v]=t;
   if(!queued[v]){queued[v]=1;todo.push(v);}
 }
}
if(edge.some(([u,v,s,w])=>height[v]<height[u]+w-13*s))throw Error("unsettled");
const max=height.reduce((a,b)=>Math.max(a,b));
if(S!==1||W!==13||V!==71031||max!==19)throw Error("replay");
console.log([V,edge.length,max,S,W,todo.length]);
```
