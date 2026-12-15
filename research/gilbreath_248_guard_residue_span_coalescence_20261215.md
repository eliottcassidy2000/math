# The 248-gap guard strip from a residue-and-span fiber

**FINITE-EXACT on an actual consecutive-prime fixture.** Write (P_i) for actual primes indexed relative to (P_0=191913031), and use ordinary absolute differences, with the prime row at depth 0 and the raw gaps at depth 1. The [frozen 248-gap response](https://github.com/eliottcassidy2000/math/blob/358e6815aea904aa345a41d7505238fc16343baa/research/weil_gilbreath_new_248_gap_exact_response_and_wheel_veto.md) keeps every other gap exact. Here instead leave *all* unnamed gaps free, retaining only the following:

1. The ordered residue word of the 303 source slots −182 through +120, modulo 56.
2. Exact labels at slots (-182,-1,0,120): respectively 191909489, 191912783, 191913031, 191914963.
3. Strict increase and avoidance of multiples of 3. No primality test on alternate labels, no test of the omitted integers, and no height bounds or comparison signs as inputs.

Exactly **96 ordered integer lifts** obey these conditions: 12 left lifts times eight right lifts on the two sides of the fixed gap. They do not all have the same raw gaps, but all their **entire** depth-54 rows agree, and 32 first agree at depth 54. Therefore the full depth-172 strip at ending slots −10 through +120 is fixed by the smaller data. In particular the seven marked heights at +16,+17,+40,+41,+42,+97,+98 must be (6,8,24,22,24,6,4). At depth 171 the ending-slot triple +96,+97,+98 is (6,0,4), so the comparison creating +98 at depth 172 is strictly right-winning, not a free sign. This obtains the supplied height values on this actual window from raw residue and spacing constraints, rather than reading any folded heights. Once the rows meet, all further folds whose source intervals stay inside the strip agree, including the downstream tests within that strip.

## Enumerating the lift fiber

On either marked segment let (r_0) be its exact left endpoint. For each successive pair of prescribed residues, add the least *positive* gap in that difference class mod (M=56), producing `r_1, ..., r_n`. Every increasing lift is uniquely (x_i=r_i+M k_i), where
```
0 = k_0 <= k_1 <= ... <= k_n = (x_n-r_n)/M.
```
Indeed each positive gap in the prescribed class is its least positive representative plus a nonnegative multiple of (M). Test whether `r_i + M*k_i` is not a multiple of 3; suffix feasibility is a monotone cumulative OR on each row of this finite lattice. The replay below enumerates exactly the surviving paths, crosses the two segments, and compares whole folded rows. This is the depth-172 counterpart of the [rootless-wheel loss ledger](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-rootless-wheel-colors.md): the fixed spans buy integer information that wheel legality alone does not supply. It also uses the same distinction as the [short span sign-relation witness](https://github.com/eliottcassidy2000/each-problem/commit/9e5029a0c7b105d37d2c3a5142723e0acf38c9a1), but the fixed observation here is an entire deep row.

**Hostile test.** Shift the actual labels at offsets −52 through −48 by −56 and leave every other label alone. The tape stays strictly increasing and retains all four exact anchors and the entire mod-56 word, but the +97,+98 depth-172 pair becomes (2,0) rather than (6,4). Three shifted labels are divisible by 3. Thus it is the *joint* residue/spacing/exclusion fiber that can recover the heights; retaining each exit's contrast alone would not distinguish this witness, since both pairs still have difference 2. This is a synthetic lift, not a prime window or a violation of the satellite descent.

**Independent resets criterion.** The only positions altered by the surviving left lifts are −163,−122,−54,−53; the right lifts alter only +32,+103,+104,+105. The nearest opposing pair is 85 positions apart. Through depth 54 no source interval can meet both supports. Thus it also suffices to replay the 12 left lifts on the actual right context and the eight right lifts on the actual left context, then glue the outcomes. More generally, if two disjoint source perturbations individually erase by depth t and their supports are separated by more than t, their superposition erases by t. This does not treat shared-source hot exits as independent.

**Scope and next test.** This is a finite arithmetic certification of the given guard strip, conditional on its observed raw residue word and marked spans. It is neither a statement that generic mod-56 words coalesce nor a proof of an eventual cap or of Gilbreath. For an extension, look for a criterion on the possible changes in the nondecreasing quotient paths that forces coalescence without enumerating each prime word. The nearby [31-cold-cell obstruction](https://github.com/eliottcassidy2000/math/commit/25f6c71f958c24d6e45e27c217822dac848838b0) explains why just transporting the difference of two hot exits is not enough.

## Replay

Save the block as a `.cjs` file and run it with Node. Trial division constructs only the actual fixture; the alternate positions are filtered solely by the listed residue, spacing and anchor conditions.

```js
const assert = require('node:assert/strict');
const P0 = 191913031;
function isPrime(x) {
  if (x % 2 === 0) return x === 2;
  for (let q=3;q*q<=x;q+=2) if (x%q === 0) return false;
  return true;
}
const p=[];
for (let x=P0-10000;x<=P0+5000;x+=2) if(isPrime(x)) p.push(x);
const j=p.indexOf(P0);
assert.equal(p[j-1],191912783);
function lift(T, M, wheel) {
  const N=T.length-1, r=[T[0]];
  for(let i=1;i<=N;i++) r.push(r[i-1]+1+(T[i]-T[i-1]-1)%M);
  const K=(T[N]-r[N])/M;
  assert(Number.isInteger(K) && K>=0);
  const can=Array.from({length:N+1},()=>Array(K+1).fill(false));
  can[N][K]=true;
  for(let i=N-1;i>=0;i--) {
    let any=false;
    for(let k=K;k>=0;k--) {
      any=any || can[i+1][k];
      can[i][k]=any && wheel.every(q=>(r[i]+M*k)%q!==0);
    }
  }
  function* go(i,k,A) {
    if(i>N){yield A.slice();return;}
    for(let l=k;l<=K;l++) if(can[i][l]){
      A.push(r[i]+M*l);
      yield* go(i+1,l,A);
      A.pop();
    }
  }
  return [...go(1,0,[T[0]])];
}
function heights(T,d,w) {
  let row=T.slice(), prev;
  for(let t=1;t<=d;t++) {
    prev=row;row=row.slice(1).map((x,k)=>Math.abs(x-row[k]));
  }
  assert.equal(row.length,w);
  return {row,prev};
}
const lo=-10, hi=120, h=182, depth=172, M=56;
const A=p.slice(j-h,j+hi+1);
assert.deepEqual([A[0],A[h-1],A[h],A.at(-1)],[191909489,191912783,191913031,191914963]);
const L=lift(A.slice(0,h),M,[3]), R=lift(A.slice(h),M,[3]);
assert.deepEqual([L.length,R.length],[12,8]);
function fold(X){return X.slice(1).map((x,i)=>Math.abs(x-X[i]));}
const reference=[A];
for(let t=1;t<=depth;t++) reference.push(fold(reference.at(-1)));
const same=(X,Y)=>X.length===Y.length&&X.every((x,k)=>x===Y[k]);
const support=(T,offset)=>[...new Set(T.flatMap(B=>B.flatMap((x,i)=>x===A[i+offset]?[]:[i+offset-h])))].sort((a,b)=>a-b);
assert.deepEqual(support(L,0),[-163,-122,-54,-53]);
assert.deepEqual(support(R,h),[32,103,104,105]);
const first=new Map();
for(const l of L)for(const r of R){
  let X=l.concat(r),t=0;
  while(t<=depth && !same(X,reference[t])){X=fold(X);t++;}
  assert(t<=54);
  first.set(t,1+(first.get(t)??0));
}
assert.deepEqual([...first].sort((a,b)=>a[0]-b[0]),[[0,1],[20,2],[21,3],[28,6],[33,12],[37,24],[41,16],[54,32]]);
const indexes=[16,17,40,41,42,97,98];
assert.deepEqual(indexes.map(k=>reference[depth][k-lo]),[6,8,24,22,24,6,4]);
assert.deepEqual([96,97,98].map(k=>reference[depth-1][k-(lo-1)]),[6,0,4]);
const H=A.slice();
for(let k=-52;k<=-48;k++) H[k+h]-=56;
assert(H.every((x,i)=>(x-A[i])%56===0 && (!i||x>H[i-1])));
assert.deepEqual(H.slice(h-52,h-47).filter(x=>x%3===0),[191911767,191911815,191911821]);
const hostile=heights(H,depth,hi-lo+1).row;
assert.deepEqual([hostile[97-lo],hostile[98-lo]],[2,0]);
console.log('96 joint lifts; all coalesce by depth 54; checked guard marks and hostile.');
```
