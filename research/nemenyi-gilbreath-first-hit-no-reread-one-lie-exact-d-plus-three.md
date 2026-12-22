# First-hit cooling: exact cost of forbidding physical rereads

## Model and result

A free binary tape has length n, marked target t with weight w and last bit 1. A first-hit certificate must accept t under at most one wrong answer and never accept a tape x failing (weight(x)=w and last(x)=1). It may decline other valid tapes; this is a marked certificate, not a universal decision tree. Queries are arbitrary nonzero binary XOR masks, each issued at most once on any transcript. Put a=w-1, b=n-w, d=max(a,b)+1=max(w,n-w+1).

**Theorem.** For d>=3 the worst-case adaptive cost is exactly d+3. With repeated probes the cost is d+2. The actual 216-entry,107-one spill therefore has no-reread cost 113 (rather than 112 with rereads). The lower bound explains why the spare-zero improvement for endpoint-only cooling does not extend to first hit. This statement is solely about free tapes, not actual consecutive primes.

## Upper bound

Pair min(a,b) opposite bits of the prefix, and mark every unpaired prefix bit and the final bit. The d independent masks Q_i ask each pair's sum or each singleton, normalized by the target answers. All-zero syndrome implies target weight and final bit, even when both bits within pairs change.

Read Q_1,...,Q_d.
* If two or more replies disagree reject.
* If exactly one j disagrees, ask Q_j+Q_k and Q_j+Q_l for distinct k,l other than j. Accept iff both agree. A target lie in the original bank leaves zero on both; a nonzero true syndrome cannot pass with at most one lie: if the initial reply is truthful the two checks reveal j, while if it was false the true syndrome is either zero or has support {j,i} with j and i distinct, and at least one of the two checks reveals it.
* If all replies agree, ask P=sum Q_i, P+Q_1, P+Q_2. Accept iff at most one disagrees. A nonzero true syndrome must have weight one (the lie already spent); each coordinate has weight >=2 in the three check columns.

All physical masks distinct on each branch by independence and d>=3. Target passes all possible lies. The maximum is d+3.

## Lower bound

Normalize every answer relative to t. Suppose a protocol uses at most d+2. Pad shorter branches by unused masks with unchanged decision. Restrict input to the d-dimensional coordinate cube C obtained by allowing flips of all majority prefix bits and the final bit, keeping the minority prefix fixed. Every nonzero flip in C is invalid.

Consider the honest target path. Its first d+1 masks must give a code on C of distance at least two: a nonzero flip with at most one changed reply can mimic the entire prefix using one lie and then agree with one of the target's two possible last answers. Consequently the code must be the dimension-d even-parity code of length d+1 (puncture any one coordinate: injective, hence bijective; its last coordinate must be the sum). In particular the first d masks are independent even on C. Write A for their full-space linear map.

Every x in the target translate of ker A must be valid: otherwise its first d replies match and its next reply is either zero or one, which can be hidden with at most one lie to mimic the honest length-(d+1) prefix. Thus the final coordinate functional vanishes on ker A, so it is a nonzero linear combination of the d syndrome coordinates. At least one unit syndrome e_j changes the last bit; the ENTIRE corresponding coset A^{-1}(e_j), measured relative to t, is invalid. Also each unit syndrome has at least one invalid representative, namely its nonzero inverse image in C.

After the first d zero answers, let q be the next mask. Every invalid representative of every unit syndrome must give q=1: otherwise it hides its single initial disagreement, passes the (d+1)-st response, and its last response is compatible with a target allowed one lie. Because one whole unit coset is invalid, q is constant there and annihilates ker A. Since all unit syndromes contain an invalid representative, q is exactly P=sum Q_i on the full space.

Now follow the target branch where q reports 1 (its lie). Every invalid unit-syndrome representative can mimic this branch with its one initial lie already spent. The final mask q' must therefore equal 1 on every such invalid representative, because target has true final normalized answer zero. Again the whole last-bit-flipped coset forces q' to annihilate ker A, and the representatives force q'=P. This is a repeated physical query, contradiction.

Thus d+2 impossible. The key is the last-bit hyperplane: endpoint-only weight can have spare-zero information in the disagreement branch, but a full invalid coset forces away every off-span direction. The proof does not assume the initial bank is paired or the protocol linear beyond individual queries.

## Replay

Exhausted one target per n,w (coordinate permutation allows this), n=3..11 and d>=3, every binary tape and every one-lie position including no lie: 496880 cases. Maximum observed queries 14. The replay tests marked soundness, target completeness and mask distinctness.

```js
const pc=x=>{let z=0;while(x){x&=x-1;z++}return z};
let count=0,max=0;
for(let n=3;n<=11;n++)for(let w=1;w<=n;w++){
 const a=w-1,b=n-w,d=Math.max(w,n-w+1);if(d<3)continue;
 const target=((1<<a)-1)|(1<<(n-1)),pairs=Math.min(a,b),Q=[];
 for(let j=0;j<pairs;j++)Q.push((1<<j)|(1<<(a+j)));
 for(let j=pairs;j<a;j++)Q.push(1<<j);
 for(let j=pairs;j<b;j++)Q.push(1<<(a+j));
 Q.push(1<<(n-1));if(Q.length!==d)throw Error("rank");
 for(let x=0;x<1<<n;x++)for(let lie=0;lie<=d+3;lie++){
  let used=new Set(),t=0;
  function ask(q){if(used.has(q))throw Error("repeat");used.add(q);return (pc(q&(x^target))&1)^Number(++t===lie)}
  let bad=[];for(let j=0;j<d;j++)if(ask(Q[j]))bad.push(j);
  let ok;
  if(bad.length>1)ok=false;
  else if(bad.length===1){let j=bad[0],rest=Q.filter((_,k)=>k!==j);ok=ask(Q[j]^rest[0])+ask(Q[j]^rest[1])===0;}
  else {let p=Q.reduce((s,q)=>s^q,0);ok=ask(p)+ask(p^Q[0])+ask(p^Q[1])<=1;}
  let valid=pc(x)===w&&!!(x&(1<<(n-1)));
  if(ok&&!valid||x===target&&!ok)throw Error(JSON.stringify({n,w,x,lie,ok}));
  count++;max=Math.max(max,t);
 }
}
console.log({count,max});
```

## Three older lenses

1. [March Zeckendorf/tournament path independence](https://github.com/eliottcassidy2000/math/commit/5466c209e2ae298bd31deab02b4abd5325ca26dc): the swap generators here form a matching, whose independent subsets preserve total weight (one free binary choice per edge). The contrast with path conflict independence is that the marked last bit must stay isolated, yielding the indispensable full invalid coset.
2. [Ternary nonagon perfect-code fibers](https://github.com/eliottcassidy2000/math/commit/21ba72205a1a9e3ed0628d2cdf6b2a8f596904fe): disjoint one-error syndrome balls were the minimum-fill mechanism; here a dimension-d punctured binary code is forced to be the even code, and the missing last-lie branch requires an actual second copy of the parity mask, not another name for the same functional.
3. [March fractional Cayley-bit ruler](https://github.com/eliottcassidy2000/math/commit/aac4f81350c7f29a24b682e51911cb4c41b48749): Q=(1+x)/(1-x) gives half-log-odds coordinate arctanh(x). Under probabilistic instead of adversarial lies, log odds of independent repeated reads add in this coordinate; the deterministic lower bound pinpoints a mask repetition that would accumulate such evidence but is forbidden in the physical no-reread model. This is a proposed probabilistic extension, not used in the theorem.

Next: incorporate actual prime adjacency constraints to see whether the full invalid coset breaks into a sparse set with a usable off-span distinguishing probe.
