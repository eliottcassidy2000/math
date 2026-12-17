# Gilbreath: the first higher rival after the dyadic mod-four read is already prime-realized

The [height-one versus height-three read](https://github.com/eliottcassidy2000/math/blob/ee7346efeed5213b3f9265648778fe4322234a19/research/gilbreath-dyadic-height-one-bit-prime-wheel-alias.md) supplies the addressed next bit of a dyadic apex, refining the [general carry code](https://github.com/eliottcassidy2000/math/commit/2089bd14c9ea50c06d64ccdf9ce8d743df15fed6). Here we keep an isolated odd left edge, compress the read to its boundary, and realize the **smallest positive odd rival that passes it**, height 5, on an actual consecutive-prime half-gap word. This is not the full prime triangle rooted at 2.

## One-sided carry telescope

Let the normalized half-gap row be \((1,2e_0,2e_1,\ldots,2e_{T-1})\), with nonnegative integers \(e_j\); \(D\) takes adjacent absolute differences. Write \(L_t\) for the leftmost height at depth \(t\), \(E_t=2(D^te)_0\) for its neighbor, and \(s_t=1_{\{L_t<E_t\}}\). There is exactly one odd entry in each row, still at the left. Taking the second bit of \(L_{t+1}=|L_t-E_t|\) gives
\[
 (L_T-1)/2 \equiv (L_0-1)/2+\sum_{t<T}(E_t/2)+\sum_{t<T}s_t\pmod2.
\]
For \(T=2^r\), the even-neighbor sum reduces to \(e_{T-1}\) modulo 2: if \(S\) shifts the divided tail then the polynomial \(\sum_{t<T}(1+S)^t=((1+S)^T-1)/S=S^{T-1}\) over \(\mathbb F_2\). So the extra read at the named boundary apex is **the XOR of its own decrease flags**, calibrated by one far-end raw half-gap divided by two. This identity is specialized to the isolated left edge. It does not assert that signs can be reconstructed from the endpoints.

## An actual consecutive-prime pair at the first useful depth in this family

```text
22,277  22,279  22,283  22,291  22,303  22,307    half-gaps 1,2,4,6,2
1,375,037  1,375,039  1,375,043  1,375,051  1,375,063  1,375,091
                                                 half-gaps 1,2,4,6,14
```
Both entire prime residue words modulo 8 agree; the full half-gap words agree modulo 4. Both isolated odd edges are 1 through depth 3; at depth 4 the first is 1 and the second is **5**. Their decrease flags at the odd edge are identical, \((1,1,0,1)\). The final even-neighbor heights are 2 and 6, whose halves agree modulo 2. Thus the mod-four read accepts both, with the same physical apex address. Positive odd heights congruent to 1 modulo 4 are \(1,5,9,\ldots\), so 5 is the sharp smallest unresolved rival. This example does not require Dickson: trial division verifies every listed prime and compositeness of every omitted odd integer.

## Admissible templates at unbounded dyadic depths, with the first difference still marked

For \(T\ge4\), take the half-gap word
\[
(1,2,4,\ldots,2(T-1),\,2(T-1)+\delta).
\]
Choose the control \(\delta=-4\). For the rival take \(\delta=+8\) when \(r\equiv2\bmod4\), and \(\delta=-8\) when \(r\) is odd. The \(\delta=-8\) case starts at \(r=3\), so all gaps are positive. The first even-tail differences are all 2 except the last \(|\delta|\). The second row is all zero except its last entry \(\bigl||\delta|-2\bigr|\), which then advances exactly one position toward the boundary in each step. Consequently \(E_0=E_1=2\); \(E_t=0\) for \(2\le t<T-1\); \(E_{T-1}=2\) for the control and 6 for the rival. All earlier \(L_t=1\); the final heights and flags are as above, with zeros padding the flag word in the middle.

The two raw-prime offset templates, **even when unioned**, are admissible at every prime. Relative to the second prime, the candidates are \(-2\), \(2j(j+1)\) for \(0\le j<T\), and \(2T(T+1)+2(\delta-2)\). At \(p=2\) they are all even offsets. Modulo 3 the quadratic prefix and \(-2\) occupy only \(\{0,1\}\), and the two allowed end shifts stay in that set since \(\delta=+8,-4\) give shifts divisible by 3, while \(\delta=-8\) is used only when \(T\equiv2\bmod3\) and gives the residue 1. At 5 the prefix occupies \(\{0,2,4\}\), and the left endpoint adds 3; the control adds a shift 3 and cannot hit 1 because 3 is not in the base quadratic image. The \(\delta=-8\) shift is 0, and the \(\delta=+8\) shift is 2 and is used only when \(T\equiv4\bmod5\), where the endpoint becomes 2, not 1. At 7 the left endpoint is already in the quadratic image of size four; the two final offsets cannot fill the field. For \(p\ge11\) the count is at most \((p+1)/2+3<p\). The shared admissibility is an unconditional wheel statement. Simultaneously finding prime values in a template at every scale, with gaps made consecutive by the [guarded-offset CRT construction](https://github.com/eliottcassidy2000/math/blob/06424be0aab4801769995ef654e8559882c96749/research/gilbreath-alternating-unit-band-sharp-primorial-and-dickson.md), would require the ensuing prime-tuples hypothesis, not CRT alone. Even that only concerns translated half-gap triangles, not the fixed wall from prime 2.

## Independent replay

```js
const d=x=>x.slice(1).map((v,i)=>Math.abs(v-x[i]));
const isPrime=n=>{if(n<2)return false;for(let j=2;j*j<=n;j++)if(n%j===0)return false;return true};
for(const pp of [[22277,22279,22283,22291,22303,22307],[1375037,1375039,1375043,1375051,1375063,1375091]]){
  const actual=[];for(let n=pp[0];n<=pp.at(-1);n++)if(isPrime(n))actual.push(n);
  if(String(pp)!==String(actual))throw Error("prime tape");
}
for(let r=2;r<=12;r++)if(r%4){
  const T=2**r, raw=delta=>[1,...Array.from({length:T-1},(_,i)=>2*(i+1)),2*(T-1)+delta];
  for(let delta of [-4,r%2?-8:8]){
    let g=raw(delta);
    for(let j=0;j<T;j++){
      if(g[0]!==1||+(g[0]<g[1])!==+(j<2||j===T-1))throw Error("flags");
      g=d(g);
    }
    if(g[0]!== (delta===-4?1:5))throw Error("height");
  }
}
```

The [dyadic flag tiling](https://github.com/eliottcassidy2000/math/commit/ff21109996514960bedab4199ce69fdfea3a2408) shows how to preserve addresses across scales; the [prime mod-four gate](https://github.com/eliottcassidy2000/math/commit/cec775e6c3cc18cfd3f572420c3be499ae6a4dc1) separates endpoint parity from magnitude; [the two Hessian axes in Mondrian](https://github.com/eliottcassidy2000/math/blob/71966b91074750d596a5af212e5145969fedd0a9/research/mondrian-24-contact-wall-forward-entropy-projection.md) likewise separate an unchanged coordinate mark from a crossing in the orthogonal component. The smallest next repair here is literal: read the neighbor's value 2 versus 6 modulo 8 at the last comparison, or retain its quotient bit rather than just its carry XOR.
