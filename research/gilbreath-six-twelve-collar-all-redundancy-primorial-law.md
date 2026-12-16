# The two 6/12 collars separate at every nontrivial redundancy

The two single-collar words A=1212221 and B=1222121 share the same [least all-prime CRT modulus at redundancy one](https://github.com/eliottcassidy2000/math/blob/5f69bf30df4d97e7fab2940c9079fadedc51772c/research/gilbreath-composite-cover-global-optima-matching-reservoir.md), namely 31#. Their joined analogues have [different global minima](https://github.com/eliottcassidy2000/math/blob/38c50ab8e973959b602e6a34403f987578fbf65e/research/gilbreath-joined-collars-global-cover-minima.md). A different split appears without joining: demand R distinct free-prime factors at every one of the 15 remaining holes, with the 2 and 3 phases fixed. This makes it possible to lose any R−1 selected free primes and *still have all holes covered*.

Write p_j for the j-th prime, starting at 2. For **every R≥2** the exact minimum CRT moduli are
`
                  A: p_(15R−9)#;         B: p_(15R−8)#.
`
The smallest possible maximum free prime is the corresponding p_j in each case. At R=2 the ratio of the minima is exactly 79 (73# versus 79#). At R=1 the displayed formula does not apply; overlaps obstruct the capacity bound.

## The slack is 11 versus 10, once and for all

For a free prime p, let a_p be the maximum legal number of outstanding holes it can strike in one phase. A bank of m distinct free primes covers at most m+Σ_p max(a_p−1,0) incidences. The nonzero surpluses, listed in prime order 5,7,11,13,17,19,23, are
`
                  A: 4,2,1,1,1,1,1;   B: 3,2,1,1,1,1,1.
`
There are no other multi-hit primes: two even offsets differ by an even number, and any prime exceeding half the span cannot strike two. The replay below checks all primes up through the half-span (33). Thus m≥15R−11 for A and m≥15R−10 for B. The product of that many smallest eligible free primes gives the stated primorial lower bound, and the last such prime bounds the cutoff from below.

At R=2 the displayed witnesses meet both bounds: all free primes through 73 for A, and all free primes through 79 for B, no exceptions. Each subsequent increment in R uses the next 15 unused primes, one per hole. These primes exceed half the span, so they can be assigned independently, and each misses every protected endpoint. This proves the whole hierarchy from two finite witnesses, not a large-R asymptotic.

This is redundancy of explicit factor receipts. It does not guarantee prime endpoints, protect the fixed 2/3 phases from deletion, or claim anything about Gilbreath's leading wall.

```js
const proof={"A":[[5,1],[7,6],[11,2],[13,8],[17,7],[19,16],[23,12],[29,8],[31,29],[37,17],[41,7],[43,42],[47,42],[53,36],[59,30],[61,30],[67,18],[71,18],[73,12]],"B":[[5,3],[7,5],[11,5],[13,3],[17,6],[19,9],[23,12],[29,8],[31,29],[37,17],[41,7],[43,42],[47,36],[53,36],[59,30],[61,30],[67,24],[71,24],[73,18],[79,6]]};
for(const [name,word,j,expected] of [["A","1212221",73,11],["B","1222121",79,10]]){
 const E=[0,4];for(const d of word)E.push(E.at(-1)+6*Number(d));
 const H=Array.from({length:E.at(-1)/2},(_,i)=>2*i+2).filter(x=>!E.includes(x)&&x%3!==2);
 const P=[];for(let p=2;p<=j;p++)if(!P.some(q=>p%q===0))P.push(p);
 let s=0;for(const p of P.filter(p=>p>=5&&p<=E.at(-1)/2)){
  const legal=Array.from({length:p},(_,r)=>E.some(e=>e%p===r)?0:H.filter(h=>h%p===r).length);
  s+=Math.max(0,Math.max(...legal)-1);
 }
 const W=proof[name];
 if(s!==expected||H.length!==15||String(W.map(x=>x[0]))!==String(P.slice(2))||
    W.some(([p,r])=>E.some(e=>e%p===r))||
    H.some(h=>W.filter(([p,r])=>h%p===r).length!==2))throw Error(name);
}
```
