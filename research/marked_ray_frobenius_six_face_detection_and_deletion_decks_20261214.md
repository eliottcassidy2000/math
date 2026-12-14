# A six-face test for every fourth-power Frobenius twin on the 17-point line

The [orbit census](https://github.com/eliottcassidy2000/abstract-structures/blob/bee20fdc922602f497a8fcbe9da146d2be28f73a/cards/marked-ray-escape/frobenius-orbit-census.md) finds two moving pairs at every size 6 through 11, and none elsewhere. **Every one of those pairs is distinguished by its six-subset deck, and none by its five-subset deck.** The two signed coordinates of the six-deck have exact Smith factors \(1,\binom{5}{k-6}\) at size \(k\). In particular a single individual class count modulo 2 suffices to tell a bank from its fourth power, provided the class can be chosen from the two pairs. The full two-coordinate linear map can nonetheless lose rank modulo 2 or 5.

Here a \(j\)-deck counts projective classes of all \(j\)-subsets with multiplicity. The two signed coordinates are the count of the first member of each moving six-pair minus the count of its opposite member. This is a direct test on unframed projective data, not a test on marked difference labels. The original [five-phase theorem](https://github.com/eliottcassidy2000/math/blob/52b50d83ba163c3f7c6ac8aa76b6b85b732e7cd4/research/grassmann_five_phase_semilinear_rigidity_and_exact_six_phase_threshold_20261214.md) explains why this is the relevant exceptional field.

## Why there are only two propagation chains

Let \(G=\mathrm{PGL}_2(\mathbf F_{16})\), \(\phi(x)=x^4\), and let \(W_k\) be the real functions of \(k\)-subsets invariant under \(G\) and negated by \(\phi\). Use the counting inner product on labeled subsets. Adjacent ranks have the usual up and down operators \(U,D=U^*\) of the Boolean lattice: \((Uh)(B)=\sum_{b\in B}h(B\setminus\{b\})\). Both preserve the indicated symmetry. Expanding the two-step paths gives \(DU-UD=(17-2k)I\) at rank \(k\) (off-diagonal terms cancel). This is the standard [Boolean-lattice raising and lowering relation](https://arxiv.org/abs/1102.0368).

By the census \(W_5=0\), so \(Dh=0\) for every \(h\in W_6\). Induction gives \(DU^rh=r(6-r)U^{r-1}h\). Consequently for \(0\le r\le5\),
\[
 \left\langle \frac{U^rh}{r!},\frac{U^rg}{r!}\right\rangle
 =\binom5r\,\langle h,g\rangle .
\]
The factor \(r!\) removes the deletion orders, so these are six-subset counts, not path counts. The census gives dimension two in every rank from 6 to 11, hence the two propagated six-face balances span every \(W_k\). A fixed class has both balances zero. On a moved class some function of \(W_k\) is nonzero, so at least one of the two balances is nonzero and changes sign on its twin. By contrast every projective class at any size at most five is fixed by \(\phi\).

More generally the argument works for any finite ground set of size \(n\), permutation group \(G\), and normalizer element inducing an involution on \(G\)-orbits: if the negative dimensions are constant \(a\) in ranks \(d,\ldots,n-d\) and zero elsewhere, then the signed \(d\)-face map spans the negative space at every rank in that interval and its squared norm multiplier is \(\binom{n-2d}{k-d}\). This transfers the census (dimensions) into an incidence witness without matching banks individually.

## Exact integral fingerprint

Encode finite points as binary-polynomial addresses modulo \(X^4+X+1\); bit 16 is infinity. An orbit name is its least nonnegative subset mask, with no relevance attached to the integer ordering beyond choosing a sign. The two positive six-orbits are masks 95 and 119, and their fourth-power partners are 111 and 123. At each size take the smaller mask from each pair, in order. This gives:

| size | representative pairs | signed six-face matrix (rows) | Smith factors |
|---:|---|---|---|
| 6 | 95/111, 119/123 | (1,0); (0,1) | 1,1 |
| 7 | 319/375, 431/463 | (-1,-2); (2,-1) | 1,5 |
| 8 | 447/509, 479/503 | (1,-3); (-3,-1) | 1,10 |
| 9 | 1407/1787, 1471/1783 | (-3,-1); (1,-3) | 1,10 |
| 10 | 1535/1791, 1919/2031 | (-1,-2); (-2,1) | 1,5 |
| 11 | 3967/4087, 6655/6911 | (0,-1); (1,0) | 1,1 |

All these projective orbits have 2040 labeled subsets (set stabilizer order two); this is checked in the replay. Thus, in signed orbit-indicator bases, the calculation above already forces \(M_k^\mathsf T M_k=\binom5{k-6}I\) and \(|\det M_k|=\binom5{k-6}\). The gcd of entries is one: its square divides the square-free column norm \(1,5,\) or \(10\). This parallels the old [determinantal-prime wheel](https://github.com/eliottcassidy2000/math/blob/e4f480fa1088714a08994d95f7f9facc52509c3a/01-canon/theorems/THM-2069-k-deletion-code-cogirth-crt-wheel.md): full rank over the rationals need not persist mod \(p\), and the integral index gives exactly the bad primes. Here the finite frame is a Boolean-lattice face operator rather than a CRT model assumption.

A precision distinction: the row gives an imbalance \(a\), and its twin gives \(-a\). These two imbalances are **equal mod 2**. The parity test mentioned above is on the count of an individual six-class (not on the imbalance): its change under fourth power is \(a\), and at least one coordinate in each row is odd.

## Ordinary unlabeled deletion deck

The complete one-point deletion census across the 80 projective classes has only four nonsingleton fibers. At size four all three classes have the same deck, as expected by triple transitivity. At size six there are just three doubletons: 95/111, 119/123, and 125/126. The last is switched by \(x\mapsto x^2\) but fixed by \(x\mapsto x^4\); both of its one-point decks consist of six copies of the five-class named 61. There are no other deck collisions, including between sizes 7 and 11 (where the analytic six-face result already distinguishes each fourth-power pair). This case is a finite deck phenomenon, not a claim about general tournament reconstruction or arithmetic descent.

## Reproducible enumeration

```js

function census(){
 const I=16,U=(1<<17)-1,V=Array.from({length:17},(_,i)=>i);
 function mul(a,b){let r=0;while(b){if(b&1)r^=a;a<<=1;if(a&16)a^=19;b>>=1;}return r;}
 function pow(a,k){let r=1;for(;k;k>>=1,a=mul(a,a))if(k&1)r=mul(r,a);return r;}
 const det=(x,y)=>x===y?0:x===I||y===I?1:x^y;
 const T=[];
 for(const a of V)for(const b of V)if(a!==b)for(const c of V)if(c!==a&&c!==b)
  T.push(V.map(x=>x===a?I:mul(mul(det(x,b),det(c,a)),pow(mul(det(x,a),det(c,b)),14))));
 const f=V.map(x=>x===I?I:pow(x,4));
 function act(m,t){let r=0;while(m){const b=m&-m;m^=b;r|=1<<t[31-Math.clz32(b)];}return r;}
 const ids=new Int32Array(U+1).fill(-1), R=[];
 for(let m=0;m<=U;m++)if(ids[m]<0){
  let count=0;for(const t of T){const h=act(m,t);if(ids[h]<0){ids[h]=m;count++;}}R.push({m,count});
 }
 const pts=m=>V.filter(i=>m>>i&1);
 const pair=m=>ids[act(m,f)];
 const rows=R.filter(r=>r.m<pair(r.m)).map(({m,count})=>{
  const n=pair(m), a=pts(m), b=pts(n), deck=x=>Object.fromEntries([...new Set(pts(x).map(j=>ids[x^(1<<j)]))].map(v=>[v,pts(x).filter(j=>ids[x^(1<<j)]===v).length]));
  return {m,n,k:a.length,count,a,b,deck:deck(m),twinDeck:deck(n),
   small:V.map(k=>{let c=0;for(let s=m;;s=(s-1)&m){if(pts(s).length===k&&ids[s]!==pair(s))c++;if(!s)break;}return c;}).slice(6,a.length+1)};
 });
 
 const base=rows.filter(r=>r.k===6);
 const M=rows.map(r=>{const v=base.map(({m,n})=>{let z=0;for(let s=r.m;;s=(s-1)&r.m){if(ids[s]===m)z++;if(ids[s]===n)z--;if(!s)break;}return z;});return [r.k,r.m,r.n,v];});
 const coll=[];
 for(const k of V.slice(2).concat([17])){
  const seen=new Map();
  for(const {m} of R)if(pts(m).length===k){
   const d=pts(m).map(i=>ids[m^(1<<i)]).sort((a,b)=>a-b).join();
   if(seen.has(d))coll.push([k,seen.get(d),m]);else seen.set(d,m);
  }
 }
 
const phi=V.map(x=>x===I?I:pow(x,2));
return {M,coll,total:R.length,orbits:rows.map(r=>r.count),extra:[125,126].map(m=>({m,pts:pts(m),orbit:R.find(x=>x.m===m).count,phi:ids[act(m,phi)],phi2:pair(m),deck:pts(m).map(i=>ids[m^(1<<i)]).sort((a,b)=>a-b)}))};


}
const out=census();
const expected=[
 [6,95,111,[1,0]],[6,119,123,[0,1]],
 [7,319,375,[-1,-2]],[7,431,463,[2,-1]],
 [8,447,509,[1,-3]],[8,479,503,[-3,-1]],
 [9,1407,1787,[-3,-1]],[9,1471,1783,[1,-3]],
 [10,1535,1791,[-1,-2]],[10,1919,2031,[-2,1]],
 [11,3967,4087,[0,-1]],[11,6655,6911,[1,0]]
];
const eq=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
if(!eq(out.M,expected)||out.total!==80||out.orbits.some(s=>s!==2040))throw Error("face census");
if(!eq(out.coll,[[4,15,23],[4,15,60],[6,95,111],[6,119,123],[6,125,126]]))throw Error("deck census");
if(!eq(out.extra.map(x=>[x.m,x.phi,x.phi2]),[[125,126,125],[126,125,126]]))throw Error("square action");
```
