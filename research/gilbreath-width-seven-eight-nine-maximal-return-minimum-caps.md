# The first caps for maximal nonlinear strip periods are 11, 27 and 40

The [six-cell nonlinear clock](https://github.com/eliottcassidy2000/abstract-structures/blob/22aeb624d6b5a50353e264b3752570b4587371b0/abstract-concepts/gilbreath-six-cell-first-nonlinear-period-sixteen.md) proves that a width-four strip cannot have period eight and that adding a column can at most double the period. Thus the cap-independent upper bound for width w≥4 is 2^(w−2). It is attained at widths **7, 8 and 9**. The exact minimum normalized caps are:

| Width | Maximal period | Least cap | One cyclic strip state at that cap |
|---:|---:|---:|---|
| 7 | 32 | 11 | (2,0,2,9,0,0,11) |
| 8 | 64 | 27 | (1,7,1,5,22,0,0,27) |
| 9 | 128 | 40 | (0,2,0,2,6,0,19,13,40) |

At each minimum cap, there is exactly one orbit of the maximal period. These are caps on the finite difference strip, not claimed minimum caps on a positive top tape or on a reset odd wall. Any displayed normalized strip r can be realized as the first difference of a positive eventually constant top tape: start at 1, take successive positive-direction increments r_i (including zero increments), and then hold the final value. Doubling that tape gives the even counterpart with the corresponding scaled heights.

## Exact cycle extension instead of enumerating every initial state

Use F(x_1,...,x_w)=(|x_1−x_2|,...,|x_(w−1)−x_w|,x_w). Enumerate primitive suffix orbits one at a time with one phase chosen per orbit. If a suffix of least period p has leftmost waveform a_0,...,a_(p−1), define the scalar return map G(x) by folding along this waveform. Its finite cycles have size at most two by the nonexpansive argument. Therefore an extension of length p is exactly a fixed point of G; an extension of length 2p is exactly a pair x<G(x), G(G(x))=x. This second inequality convention includes each pair only once. No different suffix phase can create another orbit from the same choice, since the full suffix itself has least period p.

Keep all cycles up to width three. From width four onward, retaining only orbits that attain the cap-independent width target loses no candidate for a later maximum: any smaller suffix can at most double once at each later extension. This counts exact cyclic strips, including those whose basin has no small generic representative. No transient cutoff or sampling assumption enters.

At cap just below each threshold the same cycle extension proves absence:
```
(C,w)        (10,7) (11,7) (26,8) (27,8) (39,9) (40,9)
max cycles       0      1      0      1      0      1
```
The absence propagates to every smaller cap. Different state-phase words that happen to have the same leftmost waveform are not merged in the census; the stored suffix vector keeps them separate. The exact minimum caps beyond width nine remain open here.

```js
function census(C,m){
 let seq=Array.from({length:C+1},(_,i)=>({a:[i],r:[i]}));const counts=[],W=[];
 for(let w=2;w<=m;w++){
 const goal=w<4?2**(w-1):2**(w-2), next=[];
 for(const {a,r} of seq){
   const p=a.length;if(w>=4&&(p>goal||p*2<goal))continue;
   const ret=x=>{for(const z of a)x=Math.abs(x-z);return x;};
   for(let x=0;x<=C;x++){const y=ret(x);let Q=y===x?p:y>x&&ret(y)===x?2*p:0;if(!Q||(w>=4&&Q!==goal))continue;const b=[];let q=x;for(let i=0;i<Q;i++){b.push(q);q=Math.abs(q-a[i%p]);}next.push({a:b,r:[x,...r]});}
 }
 counts.push(next.filter(({a})=>a.length===goal).length);W.push(next.find(({a})=>a.length===goal)?.r??null);if(!next.length)break;seq=next;
 }
 return {counts,W};
}
const targets=[[10,7,0],[11,7,1],[26,8,0],[27,8,1],[39,9,0],[40,9,1]];
for(const [C,m,expected] of targets){
 const {counts,W}=census(C,m);
 if((counts[m-2]??0)!==expected)throw Error([C,m,counts]);
 if(expected){
  const state=W[m-2],period=2**(m-2),first=state.join();let a=state,n=0;
  do{a=a.map((x,i)=>Math.abs(x-(a[i+1]??0)));if(++n>period)throw Error("cycle");}while(a.join()!==first);
  if(n!==period||Math.max(...state)!==C)throw Error("witness");
 }
}
```

The relation to the [cap-eight Pascal clock](https://github.com/eliottcassidy2000/math/blob/23b24e8c18944635bfb833a35fa68c8f959c11a6/research/gilbreath-cap-eight-unbounded-post-reset-pascal-periods.md) is a width tradeoff: a fixed height cap can support long clocks with enough space, but forcing the fastest doubling at each possible added column raises the minimum height. None of these positive tapes is asserted to be a consecutive-prime tape.
