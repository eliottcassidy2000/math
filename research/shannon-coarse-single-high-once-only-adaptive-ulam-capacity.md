# The single-high coarse register as a once-only ordered Ulam game

Extends [Hardy's fixed fault frontier](https://github.com/eliottcassidy2000/math/blob/e7f3897a6eb13411376f17f2b467a2c0acf761d2/research/hardy-gilbreath-coarse-single-high-slot-exact-all-fault-budget.md) and [Littlewood's all-weight result](https://github.com/eliottcassidy2000/math/blob/88bde18e7a77da8872fc112f4c38401ca4045eac/research/littlewood-gilbreath-coarse-all-weights-fault-frontier-and-two-component-count.md). The hidden variable is the location of exactly one high slot among K ordered ambiguous sites. A physical proper contiguous interval reports whether it contains that slot (with any modulus ≥2, after removing the known low baseline). One wrong answer may occur, and no physical interval is read twice along a transcript.

## Exact finite capacity

For each number m of available adaptive reads from 5 through 18, the maximum K equals

[
K_m=\max\{K:\ K+(m-1)\lceil K/2\rceil\le2^{m-1}\}.
]

The proof is an information lower bound and an exact recursive interval-policy construction at each displayed capacity. The all-m once-only extension is not claimed. The special K=2 minimal physical menu cannot correct one wrong answer at all: exactly two non-span intervals exist, and they differ on both answers. The largest K for m≤4 is 1.

| m | max K | recursive policy calls |
|---:|---:|---:|
| 5 | 4 | 31 |
| 6 | 8 | 93 |
| 7 | 16 | 255 |
| 8 | 28 | 567 |
| 9 | 50 | 935 |
| 10 | 92 | 1883 |
| 11 | 170 | 3825 |
| 12 | 314 | 7744 |
| 13 | 584 | 15488 |
| 14 | 1092 | 31099 |
| 15 | 2048 | 62537 |
| 16 | 3854 | 125048 |
| 17 | 7280 | 250570 |
| 18 | 13796 | 502177 |

At 18 reads this identifies any of 13,796 ordered high-slot positions despite one lie, while the optimal fixed bank has 20,694 readings (distance three). The compressed slot model is not an assumption of actual-prime apex necessity.

## Information and interval geometry

Let A be the candidates compatible with every answer and B those compatible with exactly one erroneous answer. If r reads remain, ordinary transcript count gives weight W=(r+1)|A|+|B|. A query with a=|A∩I|, b=|B∩I| has yes-branch weight |A|+(r−1)a+b and the complementary no branch has the remaining weight. If some state has weight above 2^r, a choice of answer preserves an overweight state down to a nonunique final state (the usual Berlekamp argument, or pad an early terminating decision tree to depth r). At the initial step B is empty, so the heavier first answer has weight at least K+(m−1)ceil(K/2); this proves the asserted upper bound on capacity. This is the same bound as Pelc's classical unrestricted one-lie game, reported in [Osthus–Watkinson, Theorem 1](https://web.mat.bham.ac.uk/D.Osthus/simpleliar2.pdf). The new restriction tested here is that physical interval readings cannot be repeated.

There is also an unrestricted-depth geometric reduction if repetitions are allowed. In the cyclic order of the surviving candidates, preserve A as one contiguous run and B as the complementary run. A circular query arc crossing their common boundary can contain any prescribed a members of A and b members of B. Its complement is also a circular arc; if the arc crosses the linear endpoint, ask the complementary linear interval and reverse the answer. After either answer, the new A is a contiguous subrun, and the surviving B (old B on the matching side plus old A on the other side) forms one run around the outside in cyclic order. Inductively every cardinality query in an unrestricted Ulam strategy is realizable by one physical linear interval, up to answer inversion, with repetitions permitted. Once-only is different: earlier questions may have boundary-equivalent physical measurements, so the replay below checks used physical intervals explicitly.

## Once-only exact policy replay

The recursive construction enumerates contiguous portions of the current ordered surviving support. For each possible pair of support endpoints, choose one unused physical interval with exactly that support, using endpoint slack (the intervening eliminated slots). This may omit valid policies that choose a different physical lift, but every returned success is a literal no-reread policy because the chosen interval ID is carried down each branch. Since the upper capacity bound is unconditional, successful constructions at it prove exactness without having to exhaust every possible failure. Both possible answer branches must succeed. The state calculation keeps A and B disjoint.

```js
function solve(K,m){
 let calls=0;
 function f(A,B,r,used){
   calls++;
   if(A.length+B.length<=1)return true;
   if(!r||(r+1)*A.length+B.length>2**r)return false;
   let C=A.map(x=>[x,1]).concat(B.map(x=>[x,0])).sort((a,b)=>a[0]-b[0]),
       total=(r+1)*A.length+B.length,a=A.length,list=[],pref=[0];
   for(let [,v] of C)pref.push(pref.at(-1)+(v?r-1:1));
   for(let s=0;s<C.length;s++)for(let t=s;t<C.length;t++){
      let w=a+pref[t+1]-pref[s];
      if(w>2**(r-1))break;
      if(total-w>2**(r-1)||s===0&&t===C.length-1)continue;
      let i0=s?C[s-1][0]+1:0,i1=C[s][0],j0=C[t][0],j1=t<C.length-1?C[t+1][0]-1:K-1,q=-1;
      outer:for(let i=i0;i<=i1;i++)for(let j=j0;j<=j1;j++){
        if(i===0&&j===K-1)continue;
        let p=i*K+j;if(!used.has(p)){q=p;break outer}
      }
      if(q<0)continue;
      list.push([Math.abs(2*w-total),q,C[s][0],C[t][0],w]);
   }
   list.sort((a,b)=>a[0]-b[0]);
   for(let [,q,s,t,w] of list){
     let Ay=A.filter(x=>x>=s&&x<=t),An=A.filter(x=>x<s||x>t),
         By=B.filter(x=>x>=s&&x<=t).concat(An),Bn=B.filter(x=>x<s||x>t).concat(Ay);
     let u=new Set(used);if(u.has(q))throw Error("reread");u.add(q);
     if(w>=total-w?f(Ay,By,r-1,u)&&f(An,Bn,r-1,u):f(An,Bn,r-1,u)&&f(Ay,By,r-1,u))return true;
   }
   return false;
 }
 return {v:f(Array.from({length:K},(_,i)=>i),[],m,new Set),calls};
}
for(let m=5;m<=18;m++){
 let K=Math.floor(2**m/(m+1));
 while(K+(m-1)*Math.ceil(K/2)>2**(m-1))K--;
 let a=solve(K,m);if(!a.v)throw Error("policy");
 console.log(m,K,a.calls);
}
```

If a physical modular reply is neither 0 nor 1, it is immediately identified as the sole wrong report; replacing it by either bit preserves the at-most-one-lie guarantee. The fixed one-lie frontier and the adaptive binary-only apex predicate use different target information. This is full location recovery.
