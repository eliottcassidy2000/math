# Two finite proof tests from the Lichtenbaum and Erdős 361 preprints

The [Hexagon record 2612.03275v1](https://hexagonmath.org/2612.03275v1) is Matsukawa and Nakano's *Lichtenbaum conjecture for number fields*, not the same-numbered arXiv paper. The authors claim the negative-integer formula including the 2-primary factor. I read their [local comparison source](https://hexagonmath.org/api/v1/works/2612.03275v1/source?path=lichtenbaum%2Fsections%2Fcomparison.tex), specifically the torsion-free projection and simultaneous substitution lemmas; this is not an audit of the full preprint. The [Zhuang–Li–Cai–Yang preprint](https://arxiv.org/html/2612.28414v1) reports a Lean-verified asymptotic answer to Erdős 361. Its safe-point reflection and prime-kernel reduction suggest a separate finite control for two prescribed targets.

## 1. A sharp heterogeneous precision budget for multilinear substitution

In the finite-module model over A_N=Z/p^N let the i-th input module have free part and torsion factors killed by p^{a_i}, with a_i=0 when there is no torsion. For a perfect Z_p cochain complex the degree-i finite coefficient input has, in a Smith chart, one group of cyclic factors from integral torsion in that degree and another from the next-degree Bockstein, truncated at N. Thus a_i is the maximum of the two untruncated exponents. This is the setting modeled by the source's torsion-free projection lemma.

Suppose the free part of input i is p^{e_i} y_i modulo p^{e_i+b}, and its torsion part is uncontrolled. Put E=sum e_i and b≥1. The exact universal common level to recover the projected multilinear read modulo p^{E+b} is

    N* = b + max(E, max over t≥1 [ t + sum_{i:a_i≥t} e_i ]),

where only thresholds t equal to some positive a_i need checking. In particular the independent worst case **is not generally E+b+max_i a_i**.

Proof: a monomial using a nonempty set I of torsion inputs is killed by p^{min_i a_i}, so its value in A_N is divisible by p^{max(0,N−min_i a_i)}. The free inputs outside I contribute another E−sum_{i∈I} e_i digits. A term with no torsion but a free approximation error already vanishes mod p^{E+b}. Thus the exact nonempty-subset test is

    N ≥ b + sum_{i∈I} e_i + min_{i∈I} a_i.

For each candidate minimum t the worst set is all inputs whose torsion exponent is at least t, because the e_i are nonnegative. The independent output level N≥E+b is necessary. Sharpness of a failed subset test is witnessed by taking one cyclic torsion summand for every i in I, free scalar coordinates on the remainder, and the multilinear monomial with coefficient p^{max(0,N−min_i a_i)}. Compare raw inputs with the same free data, one with these torsion coordinates all 1 and one with a torsion coordinate 0. If N≤a_i for some i, its truncated torsion coordinate is itself free at level N and the singleton countertest still applies. No cancellation assumption is used. At N*, the inequalities include each singleton, so the source's individual free projection modulo p^{e_i+b} also exists.

For e=(4,4,1) and a=(7,6,0), the exact bound is b+14: the pair of torsion-bearing inputs dominates either singleton. The uniform bound is b+16. For e=(2,1,4) and a=(6,1,0), it drops from b+13 to b+8. If a particular pairing structurally excludes some torsion monomials, drop those marked subsets before maximizing; one must justify the support restriction on the pairing, not infer it from a scalar determinant. This is a finite precision statement, not a change to the preprint's global comparison or its normalization.

## 2. Two simultaneous subset-sum targets have a path-and-cycle law

Let U be any allowed subset of a finite abelian group G, and fix distinct targets s,t. Remove s,t from U if singletons are forbidden too. Impose just the distinct-pair condition: no x≠y both kept with x+y=s or x+y=t. The two reflections x↦s−x and x↦t−x give two partial matchings (omit loops, i.e. a fixed point does not pair with itself). Thus the graph is a disjoint union of paths and even alternating cycles. The exact maximum retained size is

    (|U| + number of odd-vertex paths)/2.

The number of maximizing subsets is the product of (k+1) for every 2k-vertex path, and 2 for every cycle; odd-vertex paths contribute 1. On a path this follows by arranging the selected sites with at least one gap between them; on a cycle only the two alternating shores achieve maximum. This includes isolated vertices as odd paths. The proof also applies on an integer interval, where alternating cycles cannot occur, since two reflections translate by t−s≠0. For positive integer atoms all ≥L with max target <3L, this is exactly the unrestricted subset-sum answer for two targets, not merely a pairwise bound: larger subsets automatically overshoot.

For the full finite group with only pair exclusions, let J=<t−s>, d=|J|, and let f be the number of cosets x+J with 2x=s in G/J. The first reflection pairs all other cosets; each pair gives an alternating 2d-cycle by iterating the translation t−s. On every fixed coset, the two involutions in coordinates mod d are i↦k−i and i↦k+1−i. There are exactly two omitted loops in total, whether d is odd or even, and the translation makes the component connected. These components are paths on d vertices. In particular the optimum there is |G|/2 for d even, and (|G|+f)/2 for d odd. For arbitrary U, deleting vertices chops these very same components.

This is a finite reflection control inspired by the safe-point argument in Erdős 361. It is not an extension of the asymptotic theorem to multiple targets when three or more atoms fit. In the Pollock ladder, the finite graph describes how many *distinct pair addresses* one can retain while forbidding both marked totals; to transfer to cubic sums the actual supported addresses must be supplied, not replaced by a full quotient.

## Exact replay

```js
let phase=0,fiber=0,checks=0;
const mod=(x,n)=>(x%n+n)%n;
for(let n=2;n<=18;n++)for(let s=0;s<n;s++)for(let t=s+1;t<n;t++){
 const H=new Set([0]);for(let k=mod(t-s,n);k;k=mod(k+t-s,n))H.add(k);
 const d=H.size,f=Array.from({length:n},(_,i)=>i).filter(x=>H.has(mod(2*x-s,n))).length/d;
 const U=Array.from({length:n},(_,i)=>i),seen=new Set;
 let odd=0;
 for(const x of U)if(!seen.has(x)){
  let count=0;const L=[x];seen.add(x);while(L.length){const v=L.pop();count++;
    for(const y of [mod(s-v,n),mod(t-v,n)])if(!seen.has(y)){seen.add(y);L.push(y);}
  }odd+=count%2;
 }
 if(odd!==(d%2?f:0))throw Error("group formula");phase++;
 if(n>8)continue;
 for(let mask=0;mask<(1<<n);mask++){
  const V=U.filter(x=>mask>>x&1).filter(x=>x!==s&&x!==t),seen=new Set;
  let size=0,ways=1;
  for(const x of V)if(!seen.has(x)){
   let k=0,deg=0;const L=[x];seen.add(x);while(L.length){
    const v=L.pop();k++;
    for(const y of [mod(s-v,n),mod(t-v,n)])if(y!==v&&V.includes(y)){
     deg++;if(!seen.has(y)){seen.add(y);L.push(y)}
    }
   }
   size+=Math.ceil(k/2);ways*=deg===2*k?2:k%2?1:k/2+1;
  }
  let b=-1,c=0;
  for(let m=0;m<(1<<V.length);m++){
   const W=V.filter((_,i)=>m>>i&1);
   if(W.some((x,i)=>W.slice(i+1).some(y=>[s,t].includes((x+y)%n))))continue;
   if(W.length>b){b=W.length;c=0}if(W.length===b)c++;
  }
  if(size!==b||ways!==c)throw Error("independent set");fiber++;
 }
}
for(let z=0;z<4096;z++){
 const a=[z&3,(z>>2)&3,(z>>4)&3],e=[(z>>6)&3,(z>>8)&3,(z>>10)&3],E=e.reduce((s,v)=>s+v,0);
 let b=E;for(let m=1;m<8;m++){
  const I=[0,1,2].filter(i=>m>>i&1);
  if(I.some(i=>!a[i]))continue;
  b=Math.max(b,Math.min(...I.map(i=>a[i]))+I.reduce((s,i)=>s+e[i],0));
 }
 const C=Math.max(E,...a.filter(Boolean).map(t=>t+e.reduce((s,y,i)=>s+(a[i]>=t?y:0),0)));
 if(b!==C)throw Error("threshold");checks++;
}
console.log({phase,fiber,checks});
```
