# The self-converse Paley pair has 6,111 mirror-fixed Hamilton path orbits

The [second global two-orbit prime witness](https://github.com/eliottcassidy2000/math/blob/8e6ca357936d4f60eba150a86f0b734f13798fc6/research/euler-chan-pak-two-orbit-second-prime-and-converse.md) has 7·2,163,467 paths. On the quotient of paths by the simultaneous C7 rotation, the shore-swap anti-isomorphism followed by path reversal fixes exactly **6,111** classes, and pairs the remaining classes into **1,078,678** two-cycles. Thus allowing both kinds of symmetries gives 1,084,789 classes. This is a direct calculation of the action used in the converse-folded tournament model, not merely an abstract self-converse flag.

Let α(A,i)=(B,−i) and α(B,i)=(A,−i), and let ρ shift both cyclic labels by one. On paths let β be α applied to the reversed path. Since βρβ⁻¹=ρ⁻¹, within each rotation orbit fixed by β, the involution is a reflection of seven labels and fixes exactly one representative. Thus it suffices to count actual β-fixed paths. Such a path has the form
```
v1, v2, ..., v7, α(v7), ..., α(v2), α(v1).
```
Its first half uses exactly one vertex from each of the seven α-pairs, is directed, and ends at v7 with v7→α(v7). Conversely any such half-path gives exactly one fixed path, since the remaining arcs follow by anti-isomorphism. The following small subset DP tracks the α-pairs and final vertex (128 masks rather than 16,384 full vertex masks).

```js
const Z=3; // cross differences {0,1}
const al=i=>(1-Math.floor(i/7))*7+(7-i%7)%7;
function arc(i,j){
 if(i===j)return false;
 const a=Math.floor(i/7),b=Math.floor(j/7),d=(j%7-i%7+7)%7;
 if(a===b)return [1,2,4].includes(d);
 return a===0?!!(Z>>d&1):!(Z>>((7-d)%7)&1);
}
const bit=i=>1<<Math.min(i,al(i));
const D=Array.from({length:128},()=>Array(14).fill(0));
for(let i=0;i<14;i++)D[bit(i)][i]=1;
for(let m=1;m<128;m++)for(let i=0;i<14;i++)if(D[m][i])
 for(let j=0;j<14;j++)if(!(m&bit(j))&&arc(i,j))D[m|bit(j)][j]+=D[m][i];
const fixed=D[127].reduce((s,x,i)=>s+(arc(i,al(i))?x:0),0);
if(fixed!==6111||(2163467-fixed)/2!==1078678)throw Error("mirrors");
```
The seven α-pairs are the natural index set for the folded path calculation, even though the orientation between two α-pairs is not a single fixed tournament arc. One must keep the selected representative as part of the state.
