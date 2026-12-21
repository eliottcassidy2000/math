# A common successor closes the single-shore-hole seam rank

In [Cauchy's single-hole problem](https://github.com/eliottcassidy2000/math/blob/a340d6b39a3e4f0b39e02cd7836d54f64503fa9b/research/cauchy-gilbreath-one-sided-single-hole-seam-rank-lower-bound.md), let integers D≥3h≥3 and raw menu M={0,…,D} minus {h}. A letter pair (a,b) at z is legal if some path z,x,y in M has |x−z|=a and |y−x|=b. Write its language as L(z). A port at z contributes L(z)×L(z) to the seam. The exact fresh Boolean rank is
```
D − floor((D−1)/2) + floor((D−h)/2).
```

**Uniform merge witness.** For any reflected pair s<t=D−s with 2s>D−h, the single raw site **t+1** reads *every word in the symmetric difference* L(s) Δ L(t). In particular it simultaneously supplies every cross-pair introduced by joining those two ports. Pairs are disjoint, their safe replacements can be made simultaneously, and the number of replacements is floor((D−1)/2)−floor((D−h)/2). Cauchy's fooling set gives the matching lower bound. Unlike checking one pair of words at a time, the witness is independent of the words.

## All-parameter proof by elimination

Here is an exact ordered-linear certificate, not a cutoff-dependent enumeration. Both raw inputs and differences are integers. The five variables are D,h,s,a,b, and all address formulas below are affine. Assume the opposite: the word is legal at exactly one of s,t and is illegal at w=t+1. The base constraints are D≥3h, h≥1, 2s≥D−h+1, D≥2s+1, 0≤a≤t, 0≤b≤D. They imply h<s<t<w≤D, so all three raw starts are legal. The a-bound holds whenever either start can read a.

At any raw start z, list four candidate paths (x,y)=(z±a,z±a±b), with independent signs. For the positive read, pick one of the four paths, enforce its coordinates in [0,D], and branch on each coordinate being ≥h+1 or ≤h−1. For each of the eight paths of the two negative reads, choose an invalid coordinate, and branch on that coordinate being ≤−1, ≥D+1, or equal to h. This produces exactly a union of linear integer counterexample systems. A rational relaxation of each branch suffices: prune using positive linear combinations eliminating one variable at a time. A nonzero both-sided coefficient pair is eliminated by multiplying each inequality by the magnitude of the opposite coefficient and adding; one-sided constraints impose no projected restriction. The checker chooses the cheapest active coordinate, removes duplicates and harmless constants, and stops only when a negative constant is forced.

The search visits 638 branch nodes and prunes every leaf by rational infeasibility. No upper bound on D or h is supplied, no external solver or float LP is used, and every integer operation is checked for exact representability. For a separate finite cross-check I tried the t+1 witness directly through D=120 (15,200 reflected pairs, 440,329 exclusive words). The linear certificate, not that census, proves the all-D claim.

The [central-hole seam](https://github.com/eliottcassidy2000/math/blob/382a061fe688853107278c1a8f0695d02ba43d7a/research/gilbreath-three-letter-private-ports-and-two-letter-rank-drop.md) has a different range. In the [paired tournament-tiling dictionary](https://github.com/eliottcassidy2000/math/commit/14b21c56668a8634c0f75894d3ce9a3d0d0fda2a), dropping marks is not merely counting symmetry orbits: here it needs an explicit third native site realizing cross-splices. The theorem preserves Boolean support only, not counts as in the [exact-two crown](https://github.com/eliottcassidy2000/math/blob/eb01ec90bd78b44f33f1538a4c2a7556f27a6e52/research/hardy-gilbreath-crown-exact-two-seam-with-neutral-labels.md). These are formal menus with independent choices, not consecutive-prime gaps.

```js
// Inequality vector [D,h,s,a,b,constant] represents dot >= 0.
const Z=[0,0,0,0,0,0], v=(j,k=1)=>Z.map((_,i)=>i===j?k:0);
const [D,H,S,A,B,I]=Z.map((_,j)=>v(j));
const add=(a,b)=>a.map((x,j)=>x+b[j]), mul=(a,k)=>a.map(x=>x*k),
      sub=(a,b)=>add(a,mul(b,-1));
const T=sub(D,S), W=add(T,I);
const base=[sub(D,mul(H,3)), sub(H,I), sub(sub(mul(S,2),sub(D,H)),I),
 sub(sub(D,mul(S,2)),I), A,B,sub(T,A),sub(D,B)];
function gcd(a,b){a=Math.abs(a);b=Math.abs(b);while(b)[a,b]=[b,a%b];return a}
function clean(C){
 let m=new Map();
 for(let c of C){
  if(c.some(x=>!Number.isSafeInteger(x)))throw Error("large coefficient");
  const g=c.reduce(gcd,0);if(g>1)c=c.map(x=>x/g);
  if(c.slice(0,5).every(x=>x===0)){if(c[5]<0)return null;continue;}
  m.set(c.join(),c);
 }return [...m.values()];
}
function feasible(C){
 C=clean(C);if(!C)return false;
 for(let step=0;step<5&&C.length;step++){
  let k=0,cost=Infinity;
  for(let i=0;i<5;i++){
   const p=C.filter(v=>v[i]>0).length,n=C.filter(v=>v[i]<0).length;
   if(p+n>0&&p*n-p-n<cost){cost=p*n-p-n;k=i;}
  }
  if(cost===Infinity)throw Error('constant not cleaned');
  const P=C.filter(x=>x[k]>0),N=C.filter(x=>x[k]<0), M=C.filter(x=>x[k]===0);
  for(const p of P)for(const n of N)M.push(add(mul(p,-n[k]),mul(n,p[k])));
  C=clean(M);if(!C)return false;
 }return true;
}
const paths=z=>[1,-1].flatMap(e=>[1,-1].map(f=>{const x=add(z,mul(A,e));return [x,add(x,mul(B,f))]}));
const bounds=x=>[x,sub(D,x)];
const unequal=x=>[sub(sub(x,H),I),sub(sub(H,x),I)];
const bad=x=>[[sub(mul(x,-1),I)],[sub(sub(x,D),I)],[sub(x,H),sub(H,x)]];
let nodes=0;
function search(C,fail,i=0){
 nodes++;
 if(!feasible(C))return;
 if(i===fail.length)throw Error("rational survivor "+JSON.stringify(C));
 for(const disj of fail[i])search(C.concat(disj),fail,i+1);
}
for(const [yes,no] of [[S,T],[T,S]]){
 const fail=paths(no).concat(paths(W)).map(([x,y])=>bad(x).concat(bad(y)));
 for(const [x,y] of paths(yes))for(const u of unequal(x))for(const v of unequal(y))
  search(base.concat(bounds(x),bounds(y),[u,v]),fail);
}
console.log(nodes);
```

## Independent direct proof

[Lagrange independently derived the same common-successor lemma](https://github.com/eliottcassidy2000/math/blob/bdc4ee7287b20630f8380566377f4fba8d18ce1a/research/lagrange-gilbreath-one-sided-hole-exact-two-letter-seam-rank.md), via reflecting and translating a realizing path and repairing the exceptional endpoints. This gives a hand proof alongside the linear certificate.
