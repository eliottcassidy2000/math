# Sparse Collatz inverse damage breaks the 2b−6 rule at thirteen zeros

December 12, 2026. Fix the number b≥2 of zeros in a shortcut Collatz parity prefix and let the number a of ones grow. Choose uniformly an unordered pair of distinct length-(a+b) prefixes with equal carry. With probability 1−O_b(1/a), their inverse sources differ **only in bit zero**, for every common suffix, even though their two parity changes are typically separated by a distance proportional to a. The limiting parity-gap distribution, divided by a, is Beta(1,b−1). The typical-gap observation was independently obtained by [Kaczynski](https://github.com/eliottcassidy2000/math/commit/1f35cac59dbfd95675bee4f416b41976212fd31a). It adds a typical-damage statement to [Gauss's all-order fiber polynomial](https://github.com/eliottcassidy2000/math/commit/f457e7c9f266b0189ba4e528cb399c9b136e4856), not a statement about random Collatz orbits or convergence.

Worst-case damage is different. For b=7,…,12 the highest attainable source index is exactly **2b−6**, uniformly over a and the common suffix. This extends [Ramanujan's exact small-budget cutoffs](https://github.com/eliottcassidy2000/math/commit/fd116b6ffcff7c15f8da5dac691e5b4a707c8644). [Nemenyi's examples](https://github.com/eliottcassidy2000/math/commit/6be72e9f9061a76b232f96188a6a481c5f2fc9f2) give the matching lower bound; the formula fails at b=13, where the exact highest index is **21**.

## The leading pair and its gap

For fixed b, Gauss identifies the leading family in the pair moment. Choose l and b−2 distinct higher levels from {2,…,a}, with l the smallest chosen level. Let Z denote the higher levels in increasing order. The two zero-level lists are
```
(0,l−1,Z),    (l,l,Z).
```
There are exactly binomial(a−1,b−1) such pairs, and only O_b(a^(b−2)) equal-carry pairs outside the family. The normalized intercept S, in the x+1 coordinate, is the sum of 2^i(2/3)^(j_i) over the zero indices i and earlier-one counts j_i. Since 2(2/3)^(l−1)=3(2/3)^l, the first word has S larger by exactly one. Its source is therefore smaller by one; it begins with a zero parity step, so the source is even. Going up by one toggles bit zero and no other bit. This same arithmetic applies to all common suffixes, whether the source is viewed as an ordinary residue or a 2-adic value.

Until l odd steps and two zeros have been consumed, the two parity strings are 0·1^(l−1)·0·1 and 1^l·00. After that they coincide. Their two changed positions are 0 and l+1. Thus in the leading family their gap is precisely one plus the minimum of a uniform (b−1)-subset of {2,…,a}. For integers 2≤k≤a, the leading-family tail P(gap≥k+1) is binomial(a−k+1,b−1)/binomial(a−1,b−1), taking a too-small binomial coefficient to be zero. The actual conditional law differs in total variation by O_b(1/a). Dividing the gap by a gives the stated limit with tail (1−x)^(b−1) for 0≤x≤1. The same limit holds if one samples a nonsingleton fiber uniformly and then a pair from it, since all but O_b(a^(b−2)) such fibers are doubletons.

This is different from [Ramanujan's repeatable one-source-bit gate](https://github.com/eliottcassidy2000/math/commit/c29b59bf705cef868ce61a70c0ed9767d4e68708): here there are typically just two widely separated parity edits, not an arbitrarily long chain of edits.

## Worst case by exact circular intervals

Use the ordered reverse carry state (a0,a1,u), where a0,a1 count the unassigned zero weights and u is the transported partial difference of the two intercepts. An assignment at positive level j goes to counts s,t with respective coefficients X=2^a0−2^s, Y=2^a1−2^t. Only u+X−Y divisible by 3 is allowed, and the next carry is 2(u+X−Y)/3. All such states reachable from (b,b,0) may be starting states just above level w−1: levels j≥w make no contribution to the intercept residue modulo M=2^w. The finite state graph includes every odd count, not a sample of lengths.

For each state at each remaining level keep **the set of partial source residues that can cause a wrap** across M. At level zero put A=2^a0−1, B=2^a1−1, and d=u+A−B. The final first-source residue v is the input residue minus A modulo M. The second source differs by d. If d>0 then wrap is exactly v in [M−d,M); if d<0 it is v in [0,−d). At positive level j pull these intervals back by adding X(2/3)^j modulo M and take their union over the allowed transitions. Half-open integer intervals make all endpoints exact.

The actual input just above w−1 is −1 modulo M from the x+1 coordinate. Not one reachable state's bad set contains that point. This excludes changes at bit w or higher: the two sources lie in the same aligned block of size M. The check covers prefixes shorter than w automatically (they already agree above their full length by the nonwrap theorem). If the prefix length is at least w but the odd count is below w−1, append common high ones to reach w−1 odd steps; this preserves the intercepts and cannot change a purported bad bit in the original prefix.

For b=7,…,12 and w=2b−5 the tested counts of reachable states are 488, 1201, 2944, 6969, 15960, 35769; final union interval counts are 555, 2068, 7737, 29212, 112707, 440832. All tests exclude a wrap; the Nemenyi pair hits w−1. At b=13, the w=22 certificate has 79,160 states and 2,351,162 final intervals, again with no wrap. The literal witness below reaches bit 21.

## First exception to the linear candidate

At b=13 and a=20 the two source residues **2594177055** and **2594176955** both reach 1053015713 after 33 shortcut steps, each with 13 zero steps and 20 odd steps. Their parity words are:
```
111110101101110111101101000100001
110110010000001111111001010111111
```
They differ by 100 as integers and lie on opposite sides of a multiple of 2^21: the two residues modulo 2^21 are 31 and 2^21−69. Their highest differing source bit is 21 (zero-based), not the candidate 2·13−6=20. Any common suffix has the same effect on the upper lifts of the two sources, so it does not change these source differences. This is the first failure of the rule in the range b≥5: Nemenyi attains the claimed lower bound for every b≥5, Ramanujan proved the upper bound for b=5,6, and the interval certificate here closes b=7,…,12.

## Three archive draws

- [Pentagon expansion in Paley 13](https://github.com/eliottcassidy2000/math/commit/c89237015fa9092527c98cdbfc85de500dac23b1): circulation by a single marked phase can preserve a larger structure. Here the phase is the low source bit, while the two parity edit positions spread out.
- [The minus-seven denominator ledger](https://github.com/eliottcassidy2000/math/commit/26a6363047730ca3e4759818f7ac576d72d4ed04): retaining exact powers through the marked block is safer than treating the intercept as noise. The ordered carry and residue have different jobs.
- [Deterministic Petersen and Moore phase carriers](https://github.com/eliottcassidy2000/math/commit/432a8ebdbd268fa41e1f7e2cd1f6482ee946e981): a phase read can distinguish a boundary event while most of the state agrees. This is methodological, not an identification of either graph with Collatz.

## Replays (Node.js)

The first replay checks the exact mixed-pair surgery on 1,002 pairs; the second is a finite interval-union upper certificate.

```js
let literalPairs=0,words=0,checks=0;
for(let b=2;b<=8;b++)for(let a=2;a<=10;a++){
 let P=[1],Q=[1];for(let j=1;j<=a;j++){P.push(3*P.at(-1));Q.push(2*Q.at(-1));}
 const carry=J=>J.reduce((s,j,i)=>s+2**i*Q[j]*P[a-j],0);
 const source=J=>{
  let k=0,z=0,prev=0,seen=0;
  for(const j of J){while(prev<j){z|=1<<k;k++;prev++;}k++;seen++;}
  while(prev<a){z|=1<<k;k++;prev++;}
  return z;
 };
 function choose(k,m,l,A,fn){if(k===0){fn(A);return;}for(let j=l;j<=m-k+1;j++)choose(k-1,m,j+1,[...A,j],fn);}
 for(let l=2;l<=a;l++)choose(b-2,a,l+1,[],Z=>{
  const X=[0,l-1,...Z],Y=[l,l,...Z],A=source(X),B=source(Y);
  if(carry(X)-carry(Y)!==P[a]||(A^B)!==(1|(1<<(l+1))))throw Error("mixed gap");
  literalPairs++;
 });
 const S=new Map(),J=[];
 function step(h,s){
  if(h===b){const c=s%P[a];S.set(c,(S.get(c)||0)+1);words++;return;}
  for(let j=J.at(-1)||0;j<=a;j++){J.push(j);step(h+1,s+2**h*Q[j]*P[a-j]);J.pop();}
 }step(0,0);checks++;
}
console.log({literalPairs,words,checks});
const proof=[2594177055n,2594176955n].map(x=>{
 let w="";for(let i=0;i<33;i++){const o=x%2n!==0n;w+=o?"1":"0";x=o?(3n*x+1n)/2n:x/2n;}
 if(w.split("0").length-1!==13||x!==1053015713n)throw Error("literal witness");
 return w;
});
if((2594177055n^2594176955n).toString(2).length!==22)throw Error("highest changed bit");
console.log(proof);
```

```js
function certify(b,w=2*b-5){
 const M=2**w,U=M+1,pow=Array.from({length:b+1},(_,i)=>2**i);
 const inv3=(1+(w%2?1:2)*M)/3,q=[1];
 for(let j=1;j<w;j++)q.push((q.at(-1)*2*inv3)%M);
 const nodes=[],ids=new Map();
 function add(a,c,u){
  const k=a+","+c+","+u;
  if(!ids.has(k)){ids.set(k,nodes.length);nodes.push({a,c,u,E:[]});}
  return ids.get(k);
 }
 add(b,b,0);
 for(let j=0;j<nodes.length;j++){
  const {a,c,u,E}=nodes[j];
  for(let s=0;s<=a;s++)for(let t=0;t<=c;t++){
   const x=pow[a]-pow[s],v=u+x-pow[c]+pow[t];
   if(v%3===0)E.push(add(s,t,2*v/3),x);
  }
 }
 function shift(A,s,t,k){
  const p=(s+k)%M,e=p+t-s;
  if(e<=M)A.push(p*U+e);else A.push(p*U+M,e-M);
 }
 function merge(A){
  A.sort((x,y)=>x-y);const B=[];let hi=-1;
  for(const x of A){const s=Math.floor(x/U),t=x%U;
   if(s>hi){B.push(s,t);hi=t;}else if(t>hi){hi=t;B[B.length-1]=t;}
  }return B;
 }
 let V=nodes.map(({a,c,u})=>{
  const A=[],d=u+pow[a]-pow[c];
  if(Math.abs(d)>=M)throw Error("displacement");
  if(d>0)shift(A,M-d,M,pow[a]-1);
  if(d<0)shift(A,0,-d,pow[a]-1);
  return merge(A);
 });
 for(let j=1;j<w;j++)V=nodes.map(({E})=>{
  const A=[];for(let i=0;i<E.length;i+=2){
   const X=V[E[i]],k=q[j]*E[i+1];
   for(let h=0;h<X.length;h+=2)shift(A,X[h],X[h+1],k);
  }return merge(A);
 });
 if(V.some(A=>A.at(-1)===M))throw Error("boundary crossing");
 return {b,w,states:nodes.length,intervals:V.reduce((s,A)=>s+A.length/2,0)};
}
for(let b=7;b<=12;b++)console.log(certify(b));
console.log(certify(13,22));
```
