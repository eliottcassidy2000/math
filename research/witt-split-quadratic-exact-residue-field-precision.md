# Exact two-root precision over the DVR itself

Follow-up to [the local root-count budget](https://github.com/eliottcassidy2000/absolute-shtuka/blob/a76668c9e3a9aa713e8047292c3734a0f1a29321/sources/witt-symmetric-collision-dvr-precision-budget.md) and [geometric packet matching](https://github.com/eliottcassidy2000/abstract-structures/blob/b5a6d1e3bbee2d8c9e90d46cf1ae550f99a49d77/abstract-concepts/witt-two-moving-packets-exact-root-matching-precision.md). Restrict *both* packets to roots in the given DVR. For quadratics the exact threshold is arithmetic and can drop by two digits.

Fix a reference pair (a,b) in a DVR R, uniformizer π, and set d=b−a, v=val(d) (possibly infinite). Translate by a. For the new pair (x,y) after translation, the observed coefficients are the trace x+y and the centered product xy. To guarantee the unordered multiset {0,d} mod π^k, the trace needs at least k digits. Given at least k trace digits, the exact independent product budget is
```
k + min(k−1,v)             normally;
max(0,2k−3)                if R/πR=F₂ and v=k−1.
```
Thus if the original coefficients are both read at the same precision, the exact requirement is the maximum of k and the displayed product budget. Translation by a preserves congruence at a common precision. Independent product precision here refers to the centered product, not the constant term in an arbitrarily chosen original coordinate.

## Upper bounds

Write x+y≡d mod π^k. If v≥k and one of x,y is not in π^k R, then both have the same valuation t≤k−1, and val(xy)=2t≤2k−2. Thus observing product zero mod π^(2k−1) forces both inside. If v<k then the trace has valuation v. The product bound k+v first excludes both roots having the same valuation t≤v, and also excludes both having valuation below v (their product would have valuation <2v). One root therefore has valuation v and the other has valuation at least k; the trace identifies the former.

In the exceptional last-split case v=k−1, it is enough to ensure both roots belong to π^(k−1)R. If one falls below, both have the same valuation at most k−2, and the product has valuation at most 2k−4. Once both are in π^(k−1)R, trace modulo π^k says their two top digits sum to the unique nonzero digit. Over F₂ this determines their unordered pair. For k=1 there are no preceding digits, so no product observation is needed.

## Sharpness with roots in R, not just an extension

Insufficient trace cannot be repaired by arbitrary product precision: take (0,d+π^(k−1)). To witness insufficient product precision while retaining *exact* trace, use (x,d−x). For v≤k−2 or v≥k take x=π^(k−1); the product valuation is, respectively, k+v−1 or 2k−2. In both cases the root multiset changes. For v=k−1 with more than two residue elements take x=π^(k−1)u with residue u neither zero nor that of d/π^(k−1). Both valuations are k−1; the product vanishes mod π^(2k−2) but the multiset changes. For the binary last split with k≥2 take x=π^(k−2), so the product has valuation 2k−4 and the roots have left their prescribed coarse ball.

For example, with reference roots 0,4 over the 2-adic integers and target mod 8, the two coefficients mod 8 suffice instead of mod 32 in the general local budget. Mod 4 fails: (2,2) has the same coefficients there. This is a split-root effect, not an assertion about prime gap heights. The analogous difference between a coarse collision and a named history matters in [the two-boundary Gilbreath observer](https://github.com/eliottcassidy2000/abstract-structures/blob/4711ecc2e86b7aea72175cb79994c236810ce8a4/abstract-concepts/gilbreath-arbitrary-strip-exact-two-boundary-observability.md).

## Exact small replay

The replay checks common precision and one-less-digit counterexamples at every reference difference modulo 2^k for k≤7 and modulo 3^k for k≤5 (617 cases).
```js
const pow=(p,h)=>p**h;
const mod=(x,m)=>((x%m)+m)%m;
function val(x,p,k){let s=0;while(s<k&&x%p===0){s++;x/=p;}return s;}
function budget(p,k,v){return p===2&&v===k-1?Math.max(k,2*k-3):k+Math.min(k-1,v);}
let cases=0;
for(const [p,K] of [[2,7],[3,5]]) for(let k=1;k<=K;k++){
 const T=pow(p,k);
 for(let d=0;d<T;d++){
  const h=budget(p,k,val(d,p,k)),M=pow(p,h);
  const good=(x,y)=>(mod(x,T)===0&&mod(y,T)===d)||(mod(y,T)===0&&mod(x,T)===d);
  for(let x=0;x<M;x++){const y=mod(d-x,M);if(x*y%M===0&&!good(x,y))throw Error("false upper bound");}
  const m=M/p;let found=false;
  for(let x=0;x<Math.max(m,T);x++)for(let j=0;j<Math.max(1,T/m);j++){
   const y=mod(d-x,m)+j*m;
   if(x*y%m===0&&!good(x,y))found=true;
  }
  if(!found)throw Error("not sharp");cases++;
 }
}
if(cases!==617)throw Error(cases);console.log(cases);
```
