# A constant positive tail can hide an arbitrarily long odd-wall clock

The [positive-tail reheat construction](https://github.com/eliottcassidy2000/math/blob/bdd047677680ccf1f35c33ecd000af2d8e2bc35d/research/gilbreath-positive-tail-all-cap-sharp-reset-then-reheat-deadline.md) separates a first reset at 1 from permanence. Here the tail is **eventually constant**, and the entire eventual wall period is classified at cap six. This complements the [cap-eight post-reset clocks](https://github.com/eliottcassidy2000/math/blob/23b24e8c18944635bfb833a35fa68c8f959c11a6/research/gilbreath-cap-eight-unbounded-post-reset-pascal-periods.md): cap six gives unbounded periods for a marked start, not after a forced merger. It neither assumes that the actual prime-gap tail is capped nor supplies a leading-wall bound.

## At any finite cap, the eventual wall period is dyadic

After one difference row, an eventually constant top tail becomes zero past a finite address. Its rightmost nonzero cell is fixed because the neighbor to its right is zero. Work left from there. If the right neighbor is eventually periodic with period P, the left cell read every P steps follows a composition of P maps x→|x−c| on a finite interval of integers. This stroboscopic map is nonexpansive. On a periodic orbit it must preserve all pairwise distances, because none can increase and returning to the pair restores its original distance. An isometry of a finite subset of a line is identity or reflection. Thus the eventual cell period divides 2P. If the first difference row has no nonzero interior cells beyond position J, measured from the odd wall at position zero, the eventual wall period divides 2^J. This is a physical finite-support argument, not a freely chosen driver word.

## Cap six: the exact dichotomy

Let the positive even top entries be a_i∈{2,4,6}. After the first row put b_j=|a_(j+1)−a_j|, j≥1, and write X for the odd wall at that row. Then b∈{0,2,4} and eventually vanishes. At later time t≥1 the driver c_t is the apex of b_1,…,b_t.

**Case 1: some b_j is 2.** Once its index enters the top prefix, that prefix cannot have apex 4. A maximal value 4 in a cap-four difference triangle requires one parent 4 and one 0. Use the [maximal colour lemma](https://github.com/eliottcassidy2000/math/blob/449d1f2769dfd4410faec4918ea37ab25f6ea51a/research/gilbreath-cap-four-maximal-colour-and-odd-wall-reset.md): a maximal value requires a whole top interval of zeros and maxima. Indeed, in the scaled alphabet {0,1,2}, the maximal parent already has an even top interval by induction. The zero sibling overlaps it except at one endpoint, and its parity equals the parity of that last endpoint by the extreme coefficient of Pascal's rule. So that endpoint is even too. Thus c_t is 0 or 2 thereafter. The parity of c_t/2 is the Pascal read of the finite mask b_j=2:
```
c_t/2 ≡ Σ_(j≥1) 1_{b_j=2} binom(t−1,j−1) (mod 2).
```
It is periodic with power-of-two period and nonzero at the first j having b_j=2, so drivers 2 recur. After two such drivers every possible wall height (1,3 or 5) has reached 1 and stays there.

**Case 2: no b_j is 2.** Write β_j=b_j/4∈{0,1}. If all β vanish the wall is constant. Otherwise, after the first nonzero tap, the wall is in {1,3}; the tap 4 exchanges 1 and 3. An initial 5 follows the same later history as initial 3, since their first nonzero tap sends both to 1. With the bit ε=0 for height 1 and ε=1 for height 3 (also take ε₀=1 if X=5), the eventual bit is
```
ε_t = ε_0 + Σ_(j≥1) β_j binom(t,j) (mod 2).
```
Pascal XOR on the binary interior gives c_t/4 as the analogous sum of binom(t−1,j−1); summing it uses the hockey-stick identity. For J=max{j:β_j=1} the **least eventual period** is exactly 2^(1+floor(log₂ J)). To see minimality, set K=2^floor(log₂ J). The sequence has period dividing 2K by Lucas, and shifting by K changes it by Σ_(j≥K) β_j binom(t,j−K) modulo 2. That is not the zero function: on t=0,…,K−1 its binomial basis is unit-triangular and its highest coefficient is one. Hence the period does not divide K.

A top tape equal to 2 up to position J and 6 forever after is already a one-switch example: it has just β_J=1. Taking J=2^(k−1) realizes exact period 2^k for every k≥1 with strictly positive top data, and a constant tape realizes period one. Cap four or five cannot do this: positive even entries are only 2 and 4, so after one row the only drivers are 0 and 2, which can move an odd wall down to 1 but never back up. Cap six is therefore the first possible cap for unbounded eventual periods of a marked wall. This does **not** contradict [cap-six permanence after a forced merger](https://github.com/eliottcassidy2000/abstract-structures/blob/700ef8eee2909b735ed303e0b8049315e1e91760/abstract-concepts/gilbreath-cap-six-odd-wall-two-tap-reset.md): in the binary case the allowed anchors produce both heights 1 and 3 in the first row and taps 0 or 4 cannot merge them.

## Replay

Enumerate 29,520 choices of finite prefixes and odd anchors, treating the final input as the constant tail. Reduce to a finite vector after the first difference and run the actual map until a cycle appears. Counts of least periods 1,2,4,8 are 28038,42,192,1248.

```js
function period(a,s){
 const b=a.slice(1).map((x,i)=>Math.abs(x-a[i]));
 let v=[Math.abs(s-a[0]),...b];const states=[],seen=new Map();
 while(!seen.has(v.join(","))){seen.set(v.join(","),states.length);states.push(v[0]);v=v.map((x,i)=>Math.abs(x-(v[i+1]??0)));}
 const start=seen.get(v.join(",")),tail=states.slice(start);
 let L=1;while(tail.some((x,i)=>x!==tail[(i+L)%tail.length]))L++;
 const J=b.lastIndexOf(4)+1, prediction=b.includes(2)||!J?1:2**(1+Math.floor(Math.log2(J)));
 if(L!==prediction||b.includes(2)&&tail[0]!==1)throw Error([a,s,tail]);
 if(!b.includes(2)&&J){
  const initial=Math.abs(s-a[0])===1?1:3;
  for(let k=start;k<states.length;k++){
   let v=initial;for(let j=1;j<=b.length;j++)if(b[j-1]===4&&(k&j)===j)v=4-v;
   if(v!==states[k])throw Error("binomial");
  }
 }
 return L;
}
let ncases=0,counts={};
for(let n=1;n<=8;n++)for(let r=0;r<3**n;r++){
 const a=Array.from({length:n},(_,i)=>2+2*(Math.floor(r/3**i)%3));
 for(const s of [1,3,5]){const z=period(a,s);counts[z]=(counts[z]??0)+1;ncases++;}
}
console.log({ncases,counts});
```
