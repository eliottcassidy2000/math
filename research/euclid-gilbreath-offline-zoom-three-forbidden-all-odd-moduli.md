# Three consecutive forbidden bases: uniform all-odd-modulus theorem

Extending [Erdős's two-forbidden affine template proof](https://github.com/eliottcassidy2000/math/blob/82f48a40054497e476fa85dcb9df0dfaeb754bc7/research/erdos-gilbreath-offline-zoom-two-forbidden-all-odd-moduli.md), the fixed-distance offline carrier admits three consecutive forbidden bases **if and only if its odd modulus n is at least 25**. In fact every backward losing set has at most 11 elements for these odd moduli, uniformly in word length. Consequently the original raw-cap problem satisfies

    F(B) <= 2B−4 whenever the odd part of B is at least 25.

This is a uniform symbolic certificate, not a conjectural extension of the previous [first-modulus census](https://github.com/eliottcassidy2000/math/blob/87eb7a83596d3e7b618837d553ca8488cb2e6f61/research/euclid-gilbreath-offline-zoom-first-odd-moduli-five-forbidden.md). It also combines with [Littlewood's exact odd-part reduction](https://github.com/eliottcassidy2000/math/blob/9559dbd1b3004d7e8d91fa296afb9f6f48ffe393/research/littlewood-gilbreath-offline-zoom-exact-odd-part-reduction.md) for the fixed-distance carrier, but is not a matching lower bound for varying-distance raw tapes.

## Two generic variable families and a finite exceptional library

Translate and scale the forbidden interval {0,1,2} by 2(x−1), a bijection when n is odd. It becomes H={0,±2}. A backward step is H union ((S−q) intersect (S+q)). If q≠0, each nontrivial output is the set of midpoints of ordered input pairs having the same nonzero difference 2q, together with H. Our generic containers are

    A(t) = H union {±(t−2), ±t, ±(t+2)}
    B(t) = H union {±1, ±t, ±(t+2)}.

Each generic container has at most nine elements. In addition there are 16 exceptional rational containers of at most eleven points. Rather than a long list of fractions, generate them by the exact small symbolic procedure below. It closes over all ordered-pair difference groups, discarding a group whenever contained in a generic container. Start with A(t), B(t) at every rational or 3-torsion root of a t+b=0, 1<=a<=4, |b|<=8.

Why only these roots? Input affine forms have coefficient of t in {−1,0,1} and constant magnitude <=2. When two pair differences formally distinct become equal, the nontrivial equation has |a|<=4, |b|<=8. If a=0 and b≠0 it cannot occur for n>177. Otherwise change sign to make a positive. In a generic t with no such equation, pair-difference groups are exactly their formal groupings. Their outputs all lie inside A or B with affine parameter, or one of the constant rational containers. The code checks this directly using pairs representing affine forms.

At exceptional t, if the factor a is invertible mod n, substitute the rational root −b/a. The only possible noninvertible odd factor is 3. For a=3 and 3|n, solvability forces 3|b, and the roots are t=−b/3+u where u has order dividing 3. Evaluate in a formal group of rational dyadic coordinates plus an independent residue in C3. Midpoints multiply the torsion coordinate by 2, the inverse of 2 mod 3. The code includes the zero and both nonzero torsion possibilities. When rational denominators involve 3, the corresponding rational points have meaning in moduli prime to 3; for other moduli retain only the individually defined (dyadic denominator) points of each rational container. The latter are subsets of the same rational containers. All exceptional outputs not covered by the generic families become pure rational containers; the complete exceptional closure has exactly 16 listed/generated sets and no retained torsion coordinate.

## Why this proves all large odd n

Store rational coordinate v equal to three times the actual scaled point, so every formal arithmetic quantity generated is dyadic. With torsion use (v,j) representing v/3+j*u, where u has actual order three. In the mixed torsion case v/3 is dyadic. When comparing any two pair differences of a special source (including each exceptional A/B source), multiply their rational coordinate difference by the least power of two that clears its denominator. The maximum absolute nonzero integer so obtained is 177, by the exact finite calculation below. For n>177 equality of two evaluated differences forces equality of their rational parts: multiplying the modular expression by three and that power of two kills torsion and denominators. If those parts agree, a nonzero torsion difference remains nonzero because u has order three. In the torsion-free case the same numerator test applies. Thus no extra pair-difference alias occurs in these sources for any odd n>177.

It follows that every update reduces a formal-symbolic update (or a subset of one), and every formal containment transports to the actual ring. If a rational target contains points not defined in a modulus divisible by 3, omit them: all actual mapped midpoints of defined input points are themselves defined, because 2 is a unit. The generic family proof is also valid at arbitrary odd modulus after the explicit exceptional-root split. Therefore the two generic families plus 16 possible rational containers give an all-n symbolic invariant for n>177, with cardinality at most 11. For 25<=n<=177, the exact inclusion-maximal backward antichain check passes and its maximum cardinality is also at most 11. For odd n<25 with a proper three-point forbidden set, the previous census supplies full losing-set witnesses. No arbitrary-word-length horizon is used.

## Exact replay

All entries in the symbolic computation below are small dyadic rationals (the coordinate v=3x avoids non-dyadic thirds). IEEE binary arithmetic on these values is exact: all generated denominators are powers of two bounded by 8 for the retained sets; the one-step candidates likewise are dyadic with small numerators. There is no approximate comparison or numerical linear solve.

```js
const F=[[0,0],[6,0],[-6,0]];
const norm=j=>(j%3+3)%3;
function engine(generic){
 const add=(a,b)=>generic?[a[0]+b[0],a[1]+b[1]]:[a[0]+b[0],norm(a[1]+b[1])];
 const neg=a=>generic?[-a[0],-a[1]]:[-a[0],norm(-a[1])];
 const half=a=>generic?[a[0]/2,a[1]/2]:[a[0]/2,norm(2*a[1])];
 const c=v=>generic?[0,v]:[v,0],F=[c(0),c(6),c(-6)],key=a=>a.join(",");
 const sub=(a,b)=>add(a,neg(b)),sym=a=>[a,neg(a)];
 const uniq=a=>[...new Map(a.map(x=>[key(x),x])).values()].sort((a,b)=>a[0]-b[0]||a[1]-b[1]);
 const A=t=>uniq([...F,...sym(sub(t,c(6))),...sym(t),...sym(add(t,c(6)))]);
 const B=t=>uniq([...F,...sym(t),...sym(add(t,c(6))),...sym(c(3))]);
 const contains=(U,V)=>U.every(x=>V.some(y=>key(x)===key(y)));
 function covered(U){
  if(contains(U,B(c(0))))return true;
  for(let p of U)for(let t of [p,neg(p)]){
   for(let a of [-6,0,6])if(contains(U,A(add(t,c(a)))))return true;
   for(let a of [0,-6])if(contains(U,B(add(t,c(a)))))return true;
  }
  return false;
 }
 function succ(S){
  let M=new Map;
  for(let a of S)for(let b of S){
   if(key(a)===key(b))continue;
   let k=key(sub(a,b));if(!M.has(k))M.set(k,F.slice());
   M.get(k).push(half(add(a,b)));
  }
  return [...M.values()].map(uniq);
 }
 return {A,B,sub,covered,contains,succ};
}
const e=engine(false),roots=[];
for(let a=1;a<=4;a++)for(let b=-8;b<=8;b++){
 roots.push([-3*b/a,0]);
 if(a===3&&b%3===0)roots.push([-b,1],[-b,2]);
}
const Q=[],seen=new Set,inputs=roots.flatMap(t=>[e.A(t),e.B(t)]);
function insert(x){if(e.covered(x))return;let k=JSON.stringify(x);if(!seen.has(k)){seen.add(k);Q.push(x)}}
for(let s of inputs)for(let y of e.succ(s))insert(y);
for(let i=0;i<Q.length;i++)for(let y of e.succ(Q[i]))insert(y);
if(Q.length!==16||Q.some(s=>s.length>11||s.some(x=>x[1]!==0)))throw Error("finite special templates");
const g=engine(true);
for(let S of [g.A([1,0]),g.B([1,0])])for(let y of g.succ(S))
 if(!g.covered(y)&&!Q.some(s=>g.contains(y,s.map(([v,t])=>[0,v]))))throw Error("generic");
let bound=0;
for(let S of [...inputs,...Q]){
 let D=S.flatMap(a=>S.map(b=>e.sub(a,b)));
 for(let a of D)for(let b of D){
  let v=Math.abs(a[0]-b[0]);while(!Number.isInteger(v))v*=2;
  bound=Math.max(bound,v);
 }
}
if(bound!==177)throw Error("bound");

function offline(n,k,lim=100000){let full=(1n<<BigInt(n))-1n,F=(1n<<BigInt(k))-1n,rot=(s,q)=>((s<<BigInt(q))|(s>>BigInt(n-q)))&full;let Q=[F],W=new Set([F]),vis=1;for(let h=0;h<Q.length;h++){let s=Q[h];if(!W.has(s))continue;for(let q=1;q<=Math.floor(n/2);q++){let x=F|(rot(s,q)&rot(s,n-q));if(x===full)return {safe:false,vis,n:W.size};let keep=true;for(let y of W)if((x&y)===x){keep=false;break}if(!keep)continue;for(let y of W)if((y&x)===y)W.delete(y);W.add(x);Q.push(x);if(++vis>lim)return {safe:null,vis,n:W.size}}}return {safe:true,vis,n:W.size,cert:[...W].map(s=>s.toString(16))}}
for(let n=25;n<=177;n+=2){
 const r=offline(n,3,100000);
 if(!r.safe||r.cert.some(s=>BigInt("0x"+s).toString(2).replaceAll("0","").length>11))throw Error([n,r]);
}
for(let n=5;n<25;n+=2)if(offline(n,3,100000).safe!==false)throw Error(n);
```

For completeness the antichain's discarded subsets cannot produce a larger output than the retained superset, by monotonicity; full exhaustion therefore proves arbitrary word survival. The replay of the 77 small positive moduli has no limit hit; the 100000 guard returns unknown rather than declaring a successful proof. At n=3 the forbidden set is the whole ring. The odd-part lift works by retaining the same signs of all moves and translating forbidden bases, exactly as in the two-forbidden proof.

## Archive mechanisms

- [THM-5098 precision-dependent cycle cutoff](https://github.com/eliottcassidy2000/math/blob/5bf3f7722a07f99b492de31115f275bcec95ccb0/01-canon/theorems/THM-5098-precision-cycle-cutoff-and-normalized-tournament-congruences.md): separate finitely many exceptional low-valuation terms from a uniform large tail. Here determinant/numerator bounds rule out additional collisions beyond a fixed modulus.
- [S247 marked metagraph charge and response-degree laws](https://github.com/eliottcassidy2000/math/blob/5bf3f7722a07f99b492de31115f275bcec95ccb0/05-knowledge/results/session247_metagraph_weave_20261110/SYNTHESIS.md): a physically meaningful hidden state is the marked response with the relevant interaction degree. Here every individual ordered pair difference is a mark, and only its equality class decides the next losing set.
- [S218 constructive Smith-base exceptions](https://github.com/eliottcassidy2000/math/blob/5bf3f7722a07f99b492de31115f275bcec95ccb0/05-knowledge/results/session218_smith_repunit_totient_20261107/README.md): classify finite exceptional cases and give an all-base construction for the rest. Here the odd-modulus threshold separates explicitly checked small exceptions from a uniform affine certificate, without confusing different base systems.

Next: the same rational-template method may handle four forbidden bases, but new free-parameter rank or a much larger special library may be needed. It does not solve the leading prime-2 wall or any unrestricted Collatz obligation.
