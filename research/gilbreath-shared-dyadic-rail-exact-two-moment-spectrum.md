# Shared dyadic switches form a matching rail with an exact next-moment spectrum

Extend the [half-overlapping opposite switches](https://github.com/eliottcassidy2000/math/blob/0915beb3571f8bc11f94249f3047218f2629eaed/research/ramanujan-gilbreath-opposite-dyadic-switch-sharp-shared-support.md) from two choices to a whole bank. Assume a grade-k distinct switch factors as P(W)=(W^H−1)R(W), where R has support in [0,H), signed coefficients ±1, and 2^(k−1) sites. This includes dyadic products by taking H to be the largest lag. Write v for the leading binomial moment of P and u for the next.

Use switches P_j(W)=(-1)^j W^(jH) P(W), j=0,…,E−1. The reserved blocks are R shifted by 0,H,…,EH. Edges j and j+1 share exactly one block, where their coefficients agree, so the entire bank has consistent initial occupancy. Nonadjacent edges have disjoint sites. Therefore the simultaneous legal selections of these switches are **exactly the matchings of an E-edge path**. A chosen matching J pays
```
A = v sum_(j in J) (-1)^j
B = u A/v + Hv sum_(j in J) j(-1)^j.
```
For E=2M, the leading range is the full integer interval −M,…,M in units of v. The rail reserves (2M+1)·2^(k−1) sites instead of 2M·2^k for separate plus and minus copies, at unchanged toggle count per activation. One achieves each leading payment by using only its sign's edges, not by choosing adjacent switches.

At fixed positive payment mv (0≤m≤M), using exactly m positive switches gives a full progression of next moments with **m(M−m)+1** entries at pitch 2Hv: the sums of m distinct indices in 0,…,M−1 fill their whole range. At net leading payment zero, one positive and one negative switch give signed offsets B/(Hv) equal to every odd value in [−(2M−1),2M−3] **except −1 and 1**, which would require sharing a site. Thus even the paired-bank neutral moves have a genuine missing pitch near zero.

## Exact mixed-sign rule

Fix a sign word s_1,…,s_m in selection order. Take the leftmost matching with this word: the first edge is 0 for + and 1 for −; thereafter increase the index by 2 if the sign stays the same and by 3 if the sign changes. Denote the indices by a_i. If a_m≥E the word does not fit. All other realizations are exactly j_i=a_i+2x_i with 0≤x_1≤…≤x_m≤T=floor((E−1−a_m)/2). Thus the extra signed index sum equals twice a nonnegative combination of the suffix sums of the word, using at most T terms: use x_i−x_(i−1) copies of the i-th suffix sum. Include zero to make exactly T terms. Those suffix sums together with zero fill the integer interval [l,h] between their minimum and maximum because successive suffixes differ by one. Hence the exact contribution for the word is a progression at pitch 2 from sum_i s_i a_i+2Tl to sum_i s_i a_i+2Th. Taking the union over words with a given signed count gives the full next-moment spectrum, without assuming that a convex interval alone suffices.

## Replay

```js
const add=(M,k,v)=>{if(!M.has(k))M.set(k,new Set());M.get(k).add(v);};
function actual(E){const M=new Map;
 for(let v=0;v<2**E;v++){
  if(v&(v>>1))continue;
  let word="",B=0;for(let j=0;j<E;j++)if(v>>j&1){word+=j%2?"-":"+";B+=j*(j%2?-1:1);}
  add(M,word,B);
 }
 return M;
}
function predict(E,word){
 if(!word.length)return [0];
 let a=word[0]==="+"?0:1,base=0,i=0;
 for(let i=0;i<word.length;i++){
  if(i)a+=word[i]===word[i-1]?2:3;
  base+=a*(word[i]==="+"?1:-1);
 }
 let t=Math.floor((E-1-a)/2),r=0,l=0,h=0;
 if(t<0)return [];
 for(let i=word.length-1;i>=0;i--){r+=word[i]==="+"?1:-1;l=Math.min(l,r);h=Math.max(h,r);}
 return Array.from({length:t*(h-l)+1},(_,i)=>base+2*(t*l+i));
}
for(let E=1;E<=16;E++)for(const [word,V] of actual(E))
 if(predict(E,word).join()!==[...V].sort((a,b)=>a-b).join())throw [E,word];
```

This is an exact reserved-bank construction, not a placement on a prescribed decic chart. Adjacent edges are alternatives only; toggling both would violate the no-reuse condition.
