# Binary cyclic orders: exact first gap at every density, and a semigroup model near the top

[Shannon's binary area gap](https://github.com/eliottcassidy2000/math/blob/f79a7b4362716d8ddf9aa857ee7f359ac356c62f/research/marked-smith-binary-cyclic-lightest-window-first-area-gap.md) handles density 1/b. The first gap and its equality case extend to **all** binary densities. At coprime density the entire low-deficit part has a different description: numerical semigroups, with the genus precisely the area deficit.

A marked binary weight word has n positions and k ones. Let S_j be the prefix sum, extended by S_(j+n)=S_j+k. The cyclic order condition is S_(i+j)≥S_i+S_j, equivalently the marked prefix is a lightest cyclic window of its length. Write g=gcd(n,k), b=n/g, a=k/g. The pointwise upper bound is M_j=floor(aj/b); the mechanical word attains it. The area is Σ_(1≤j<n)S_j, which controls the local order index in [the cyclic realization](https://github.com/eliottcassidy2000/math/blob/efb5de7ac88cc188f55ea65564697c4b2bb8a273/research/marked-smith-rational-alias-equal-discriminant-rank-eight.md). Deficits are measured from the mechanical area.

## Exact first positive deficit, including equality

* If g>1, let q be the smallest prime divisor of g. The first deficit is g−g/q, and the unique attaining marked word is obtained by decreasing M_j by 1 exactly when b|j and bq∤j.
* If g=1 and 1<k<n−1, the first deficit is 1, attained by a unique marked word. Decrease M_j by 1 at the unique index with k j≡1 mod n.
* If k=1 or n−1 the mechanical word is the only marked word. The trivial all-zero or all-one cases are also forced.

For g>1 the least period is b d with d|g. Equality at a prefix j that is a multiple of b is equality with the cyclic-window average, so that equality forces period j (subtract adjacent windows). If d=1 the word is mechanical; otherwise at least g−g/d of those prefixes lose a digit. The smallest loss occurs only with d=q, and equality forces all other prefixes to be unchanged. The displayed construction is binary because the mechanical word has a 1 at a multiple of b followed by 0. The one-step shifts occur at disjoint cuts. The resulting prefixes are superadditive: a deficit in i+j when neither summand is divisible by b is paid by the carry because the residues ai,aj modulo b are nonzero and complementary. When both are divisible by b, a deficit in their sum forces at least one summand deficit. There is no other case with a deficit at i+j.

For g=1, shift to residue coordinates r=kj mod n. The binary and ring conditions can be read from the one changed prefix. If only residue r is decreased, with 2≤r<n, a zero-carry split r=1+(r−1) gives a contradiction, since neither summand is the deficient residue. For r=1 the only zero-carry decompositions involve 0, so the decrease preserves superadditivity. Its preceding step is a 1 (1<k), and the following is 0 (1+k<n). Thus it is an actual right shift at that unique cut. A word with one 1 must mark it last by the lightest-window property; reverse-complement gives the one-zero case.

## Exact semigroup condition at every coprime density and every genus

The binary condition has a complete characterization, not just an interior estimate: the semigroup must contain **both k and n−k**. If k belongs, closure gives w_(r+k)≤w_r+k. Conversely that inequality at r=0 forces the least representative w_k to be k. Applying the same argument with n−k gives w_r≤w_(r+k)+(n−k), with converse by taking r=n−k. The two inequalities force the binary increment because their endpoints differ by n and the representatives have the required residue. So the full area distribution at coprime n,k is the genus distribution of numerical semigroups containing ⟨k,n−k⟩. In particular it can be enumerated by removing gaps from the finite gap set of that two-generator semigroup, retaining precisely the removals that give an additive complement. Genus near zero is unrestricted as soon as both generators exceed the largest possible gap 2h−1. This is a semigroup closure test, not a count of all semigroup ideals or a rational Catalan identity.

## Full small-deficit layers at coprime interior density

Assume gcd(n,k)=1. View the deficits in residue coordinates as E_r=M_j−S_j where r=kj mod n. Put w_r=r+n E_r. The prefix superadditivity inequality becomes exactly

    w_((r+s) mod n) ≤ w_r + w_s.

It says that the union of the arithmetic rays w_r+n Z_(≥0) is a numerical semigroup containing n, with those w_r its least representatives. Conversely any such semigroup gives superadditive prefixes. Each residue has E_r gaps, so the genus equals the area deficit. The extra binary condition is not automatic at arbitrary genus: it is exactly that w_((r+k) mod n)−w_r is k or k−n for every r.

However, **if min(k,n−k)≥2h**, the binary condition is automatic at deficit h. A numerical semigroup of genus h has no gaps above 2h−1: if F is its largest gap, each pair x,F−x contributes at least one gap, so F+1≤2h. Since n is larger, the E_r are simply indicators of gaps r<2h. Adding k cannot send one gap to another. A gap at the initial residue moves to a non-gap without wrap, so the decrease of E is paid by a binary 1. A non-gap with successor a gap must wrap (the endpoint gap is smaller than k), so the increase of E subtracts exactly that wrap. If neither is a gap, the usual mechanical increment remains. This proves a bijection between marked binary words of deficit h and *all* numerical semigroups of genus h in the stated interior range. There are respectively 1,1,2,4,7,12,23,39 words at deficits 0,…,7 whenever each deficit is in range. The noncoprime full distribution and a closed genus enumeration beyond the interior stable range remain open here.

This applies to the actual discriminant index of the monomial orders, not a reconstruction of the Project 11 quotient.

### Replay
```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
let checked=0;
for(let n=2;n<=16;n++){
 const buckets=Array.from({length:n},()=>new Map());
 for(let mask=1;mask<(1<<n)-1;mask++){
  const P=[0];for(let i=0;i<n;i++)P.push(P[i]+(mask>>i&1));
  const k=P[n];for(let i=1;i<n;i++)P.push(k+P[i]);
  let good=true;
  outer:for(let i=1;i<n;i++)for(let j=1;j<n;j++)if(P[i+j]<P[i]+P[j]){good=false;break outer;}
  if(!good)continue;
  const a=P.slice(1,n).reduce((u,v)=>u+v,0),c=buckets[k];
  const z=c.get(a)??[];z.push(mask);c.set(a,z);
 }
 for(let k=1;k<n;k++){
  const G=gcd(n,k), b=n/G,a=k/G, M=Array.from({length:n+1},(_,i)=>Math.floor(k*i/n)),max=M.slice(1,n).reduce((s,t)=>s+t,0);
  const o=[...buckets[k].keys()].sort((a,b)=>b-a);
  if(o[0]!==max||buckets[k].get(max).length!==1)throw Error("maximum");
  if(k===1||k===n-1){if(o.length!==1)throw Error("extreme");continue;}
  let loss=1;
  if(G>1){let q=2;while(G%q)q++;loss=G-G/q;for(let j=b;j<n;j+=b)if(j%(b*q))M[j]--;}
  else {let j=1;while(a*j%n!==1)j++;M[j]--;}
  const v=M.slice(1).reduce((s,x,i)=>s+((x-M[i])<<i),0);
  if(o[1]!==max-loss||String(buckets[k].get(o[1]))!==String([v]))throw Error([n,k,o[1],max-loss]);
  checked++;
 }
}
console.log(checked+" nontrivial densities with a unique next-area word");
const expected=[1,1,2,4,7,12,23,39];
let tested=0;
for(let h=0;h<=7;h++){
 const n=4*h+5,k=2*h+2; // consecutive gcd(n,k)=1, min(k,n-k)>=2h
 const M=Array.from({length:n+1},(_,i)=>Math.floor(k*i/n));
 let gentr=0;
 for(let mask=0;mask<1<<(2*h);mask++){
  const G=new Set();for(let i=1;i<=2*h;i++)if(mask>>(i-1)&1)G.add(i);
  if(G.size!==h)continue;
  let semigroup=true;for(const g of G)for(let j=1;j<g;j++)if(!G.has(j)&&!G.has(g-j))semigroup=false;
  const P=M.map((u,i)=>u-Number(G.has(i*k%n)));for(let i=1;i<n;i++)P.push(k+P[i]);
  let ok=true;for(let i=0;i<n;i++)if(P[i+1]-P[i]<0||P[i+1]-P[i]>1)ok=false;
  for(let i=1;i<n;i++)for(let j=1;j<n;j++)if(P[i+j]<P[i]+P[j])ok=false;
  if(ok!==semigroup)throw Error([h,[...G]]);
  if(ok)gentr++;tested++;
 }
 if(gentr!==expected[h])throw Error([h,gentr]);
}
console.log(tested+" proposed semigroup gap sets checked");
```
