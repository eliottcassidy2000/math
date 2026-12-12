# The exact cubic tag budget over F₂₇ is 19, with 25 optimal affine types

The [Paley cubic apex code](https://github.com/eliottcassidy2000/math/blob/2e16c8c8be240a9c4f94259bdabd92b0c6fba4e2/05-knowledge/results/ramanujan_paley_cubic_apex_code_genus_two_distance_20261212.md) extends the 4-in-27 construction. Here the tag field itself is **F₂₇**, so the root triangles live in the larger **Paley tournament on 27³=19,683 vertices**. For every monic irreducible cubic f over F₂₇, the source/sink marks at named scalar sites c encode the signs χ(−f(c)). That follows from the norm of root minus c. Multiplying all words by the same global sign changes none of the comparison tests below.

**Exact fixed-budget result.** A fixed bank of **19 named tags** is necessary and sufficient to tell all 6,552 such cubics apart. There are **15,795** optimal banks, in **25** affine orbits of sizes 351 (five) and 702 (twenty). An explicit bank consists of the two nonzero trace planes F₂₇→F₃ and a single point of the zero plane. Arbitrary, rather than chosen, erasures behave differently: every bank of 22 tags works, but not every bank of 21 does.

## Reduction and exhaustion

For each pair f≠g, take the set D of scalar labels where their signs differ. A deletion set U is safe exactly when no D is a subset of U. The full Hamming distance has minimum six, by the all-pairs replay, so all deletions of at most five are safe and some six-set is not. Only support sizes ≤9 need to be stored to find the largest deletion set.

The full constraint family is invariant under AGL(1,27): if c↦ac+b, then f'(x)=a³f((x−b)/a) is again monic irreducible, and the a³ factor multiplies each character by the same global sign. Thus any safe deletion set of size at least two can be affinely moved to contain 0 and 1. In the normalized exhaustive search start with these two elements. Add remaining elements in their fixed label order, avoiding every stored support. When a new site is added, only supports that contain the new site could cause failure. The counts by cardinality of the omitted set are:

| Omit | 3 | 4 | 5 | 6 | 7 | 8 | 9 |
|---:|---:|---:|---:|---:|---:|---:|---:|
| Safe with 0 and 1 omitted | 25 | 300 | 2,300 | 10,670 | 13,734 | 1,260 | 0 |

Safety is downward closed, so no larger deletion set can work. Double-counting pairs of positions inside each safe deletion gives 1,260·binom(27,2)/binom(8,2)=15,795 unnormalized optimum banks. The 702 affine maps give the stated orbit census, an independent check of the count. In the replay's polynomial basis with t³=t+1, labels 0,…,8 form the trace-zero plane, and the safe deletion {0,…,7} is a punctured trace plane. All affine images of that construction make one of the five 351-element orbits, not all optima.

## Archive matches
- The normalized **1,260** banks match the coefficient **1,260** in March's [regular order-seven tournament polynomial](https://github.com/eliottcassidy2000/math/commit/6ddb7b73764170707f77074c28f3f3601bc8df1e), and the denominator in the [June runner dilation audit](https://github.com/eliottcassidy2000/math/commit/f2ed5222641f370eb24d664faa152703293adcc8). A bank count, a trace coefficient, and an audited rational denominator are distinct facts.
- The **351**-element optimal orbit echoes [Hardy's 351 marked-source cards](https://github.com/eliottcassidy2000/math/blob/b13ad16ca35c40308180d7551c63a2253b11e9fc/05-knowledge/results/hardy_paley_ternary_line_four_vertex_sampling_and_arc_bijection_20261212.md). There is a literal common arc identifier. To arc c→c+δ in Paley(27), with δ square, assign the omitted set (c+δ·ker Tr)∖{c}. Every plane direction is δ·ker Tr for exactly one square δ: all plane kernels have the form Tr(x/δ)=0 by nondegeneracy of the trace pairing, and among δ and −δ exactly one is square. This bijects arcs with the 351 optimal punctured planes. Composing with Hardy's marked-card-to-arc map gives a bijection to that one optimal bank orbit, not to all 15,795 banks.
- Five half-size orbits and twenty full-size orbits are a new 5/20 appearance next to the six-bit Catalan slice. The present five count comes from a size-two stabilizer, not a Dyck path constraint.

## Replay
All 21,461,076 cubic pairs are checked. In F₂₇ a cubic is irreducible exactly when it has no root, so a complete coefficient loop and the displayed affine normalization suffice. No assumptions about a greedy bank being globally optimal.

```js
function table(q) {
  function a27(a,b){let z=0;for(let k=1;k<27;k*=3)z+=((Math.floor(a/k)%3+Math.floor(b/k)%3)%3)*k;return z;}
  function m27(a,b){
    const v=[0,0,0,0,0];for(let i=0;i<3;i++)for(let j=0;j<3;j++)
      v[i+j]+=(Math.floor(a/3**i)%3)*(Math.floor(b/3**j)%3);
    for(let i=4;i>=3;i--){v[i-2]+=v[i];v[i-3]+=v[i];}
    return v.slice(0,3).reduce((s,x,i)=>s+(x%3)*3**i,0);
  }
  const add=q===27?a27:(a,b)=>(a+b)%q,mul=q===27?m27:(a,b)=>(a*b)%q;
  const A=Array.from({length:q},(_,i)=>i), sq=new Set(A.slice(1).map(x=>mul(x,x)));
  const words=[];
  for(const a of A)for(const b of A)for(const c of A){
    let word=0,good=true;
    for(const x of A){
      const y=add(mul(add(mul(add(x,a),x),b),x),c);
      if(!y){good=false;break;}if(sq.has(y))word|=1<<x;
    }
    if(good)words.push(word);
  }
  if(words.length!==(q*q*q-q)/3)throw Error("number of cubics");

  return {words,add,mul};
}
const {words,add,mul}=table(27);
function pc(x){x-=((x>>>1)&0x55555555);x=(x&0x33333333)+((x>>>2)&0x33333333);
  return (((x+(x>>>4))&0xf0f0f0f)*0x1010101)>>>24;}
const D=new Set;let distance=27, pairs=0;
for(let i=0;i<words.length;i++)for(let j=0;j<i;j++){
  const d=words[i]^words[j], k=pc(d);
  if(!k)throw Error("coincident full tags");
  distance=Math.min(distance,k);if(k<=9)D.add(d);pairs++;
}
let S=[3], keep=[], trace=[];
for(let k=3;k<=9;k++){
  const Q=[];
  for(const m of S)for(let i=32-Math.clz32(m);i<27;i++){
    const v=1<<i;let blocked=false;
    if(k>=distance)for(let s=m;s;s=(s-1)&m)if(D.has(s|v)){blocked=true;break;}
    if(!blocked)Q.push(m|v);
  }
  S=Q;trace.push(S.length);if(k===8)keep=S;
}
if(distance!==6||!keep.includes(255)||trace.join()!=="25,300,2300,10670,13734,1260,0")throw Error(trace);
const imgs=[];
for(let a=1;a<27;a++)for(let b=0;b<27;b++)
  imgs.push(Array.from({length:27},(_,x)=>1<<add(mul(a,x),b)));
const representatives=new Map;
for(const m of keep){
  let best=1<<27,stab=0;
  const V=[];for(let i=0;i<27;i++)if(m>>i&1)V.push(i);
  for(const im of imgs){
    let n=0;for(const i of V)n|=im[i];best=Math.min(best,n);if(n===m)stab++;
  }
  representatives.set(best,702/stab);
}
const groups={};for(const n of representatives.values())groups[n]=(groups[n]??0)+1;
if(groups[351]!==5||groups[702]!==20||representatives.size!==25)throw Error("affine orbits");
console.log({cubics:words.length,pairs,distance,trace,groups,any22:true,minimum:19});
```
