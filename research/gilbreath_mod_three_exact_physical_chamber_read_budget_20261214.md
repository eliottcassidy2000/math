# Exactly 2r−2 physical squared-apex reads modulo 3

**Theorem.** At depth r ≥ 2 (r top increments, r+1 top sites), the exact worst-case number of squared-apex chamber queries modulo 3 is 2r−2, even allowing adaptive queries. A single fixed bank of that size works over every 3^a; the optimality claim also holds for odd a by scaling. “Chamber” means a physically realizable pattern of strict signs, not merely an arbitrary linear probe. This does not prescribe the chamber of a prime window or bound its orange height.

## Reverse synthesis: every row with both endpoints nonzero is physical mod 3

Start the backwards walk on forms at (1). For a predecessor vector b of length n−1, one step sends it to (b₁,b₂−b₁,…,bₙ₋₁−bₙ₋₂,−bₙ₋₁), then allows independent coordinate signs. For a desired form c of length n with c₁=1 and cₙ=±1 in F₃, choose b₁=1. On each interior index j let bⱼ=bⱼ₋₁ if cⱼ=0 and bⱼ=−bⱼ₋₁ otherwise. Every bⱼ is a unit; by induction this smaller row is itself realizable. Over F₃ a nonzero difference of the two unit colors can be signed to either target unit. The endpoints also admit either unit sign. This gives the desired chamber and an explicit integer row lifting c, with both endpoint coefficients exactly ±1. At length one use (1).

For strict realizability, choose a positive apex and construct all parent rows backwards, selecting a sufficiently large starting constant at each level and then imposing the prescribed signed increments to realize the positive child row. This produces strict positive differences at every gate. Scaling the top by a large multiple of the modulus and then adding arbitrary top residue representatives preserves all signs and realizes any prescribed residues. Thus the backward compiler uses genuine chambers, even though the chamber of a fixed prime window is not selectable.

## A fixed physical bank

Use forms reducing modulo 3 to A=x₁+xᵣ, B=x₁−xᵣ, and A±xᵢ for each 1<i<r. The same bank of actual integer chambers is used at all powers. At 3, comparing the squares of A+xᵢ and A−xᵢ to A² and adding the two differences forces 2xᵢ²=0. The equality A²=B² forces x₁xᵣ=0. The bank therefore accepts exactly zero and the two endpoint axes, precisely the universal-square inputs: those inputs clearly pass every chamber, and any universal-square input passes the bank. The residues of the bank span F₃ʳ (A,B, and one read per interior coordinate already suffice for rank).

At 3^a remove the common factor 3^b from the input. If 2b≥a there is nothing to test. Otherwise the normalized input is primitive and the comparisons reduce to equality modulo 3^(a−2b). Reduction modulo 3 forces the input onto one specific endpoint axis, not zero. Normalize the signs of the bank at that endpoint; every endpoint coefficient is exactly 1 after this normalization. All normalized read values now coincide modulo 3 and are units. Since the sum of any two is a unit mod 3, equality of squares forces equality of the read values modulo 3^(a−2b). The rank-r bank then forces the normalized input to be the common read value times the chosen endpoint vector, at this normalized precision. This suffices for every chamber square.

For optimality use [the all-one transcript support bound](https://github.com/eliottcassidy2000/math/blob/152da975103be2697f046d7608cfe7be0a319a34/research/gilbreath_mod_three_square_chamber_query_near_exact_20261214.md): the queried rows on the transcript of e₁ have rank r, or their kernel produces more than four accepted inputs. The first r independent reads yield an r-dimensional sign cube. Each additional mod-three square-one test is the nonvanishing of one linear form. The product for m−r additional queries has support exactly four, so multilinear support ≥2^(r−(m−r)) gives m≥2r−2. Odd a=2s+1 reduces exactly to mod 3 on inputs divisible by 3^s, so even adaptive strategies have the same lower bound there. No assertion of optimality at even a > 0 is needed for the uniform bank. At r=3 the exact bank has four reads in the 64-chamber board.

## Archive transfer

[Local edits vs. reads](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/local-update-global-read/README.md) supplied the transcript lower bound. Three routes that mattered: [staircase tilings as Boolean transport](https://github.com/eliottcassidy2000/math/blob/d01811f37d5567bc00c7d320541b5b939fb9a740/07-reflections/staircase-transport-is-boolean-transport.md) suggests treating the zero/nonzero mask as successive binary transitions; [tournament wavelet lifting](https://github.com/eliottcassidy2000/math/blob/c8eb4fdedcb93257970a620d7a674ca77c0ef93a/04-computation/tournament_wavelet.py) suggests retaining two common boundary channels and storing only their signed local detail; [graceful matching support](https://github.com/eliottcassidy2000/math/blob/c9800f81bc1e1e41e239aae9c898e9bbc4e2b3b7/05-knowledge/results/dynamics_labeling_entry_20261019/GRACEFUL_RELEASE_AND_MATCHING_SUPPORT.md) suggests checking rank after quotienting the shared structure rather than counting masks. None identifies prime statistics with tournament statistics.

## Exact replay

The following JS (using console.log in place of text) checks 1,189,728 input windows.

```js
function chamber(c) {
 if(c.length===1)return [c[0]===1?1:-1];
 const b=[1];for(let i=1;i<c.length-1;i++)b.push(c[i]===0?b[i-1]:3-b[i-1]);
 const v=chamber(b);let a=[v[0],...v.slice(1).map((x,i)=>x-v[i]),-v.at(-1)];
 const mod=x=>(x%3+3)%3;
 return a.map((x,i)=>mod(x)===c[i]?x:-x);
}
function bank(r) {
 const a=[1,...Array(r-2).fill(0),1], b=a.slice();b[r-1]=2;
 const w=[a,b];for(let i=1;i<r-1;i++)for(const t of [1,2]){let c=a.slice();c[i]=t;w.push(c)}
 return w.map(chamber);
}
let total=0;
for(const [r,a] of [[2,4],[3,4],[4,3],[5,2],[7,1],[10,1]]){
 const m=3**a,P=bank(r);
 for(let k=0;k<m**r;k++){
  let x=Array.from({length:r},(_,i)=>Math.floor(k/m**i)%m),b=0;
  while(b<a&&x.every(y=>y%3**(b+1)===0))b++;
  const square=v=>v.reduce((s,h,i)=>s+h*x[i],0)**2%m;
  const got=P.every(v=>square(v)===square(P[0]));
  const y=x.map(z=>z%3**(a-b));
  const expected=2*b>=a||y.every((z,i)=>i===0||z===0)||y.every((z,i)=>i===r-1||z===0);
  if(got!==expected)throw Error(JSON.stringify({r,a,x,P}));
  total++;
 }
}
console.log(total);
```
