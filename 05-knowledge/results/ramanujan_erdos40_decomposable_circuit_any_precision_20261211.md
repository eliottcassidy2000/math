# Any fixed positive precision forces large deterministic decomposable circuits

**PROVED (representation obstruction, not Erdős #40).** Fix the base \(b\ge2\) and ordered sum multiplicity \(R\). Suppose \(A\) is a family of \(n\)-digit inputs with at most \(R\) ordered representations of each integer sum, and \(|A|\ge b^{n/2-o(n)}\). Let a deterministic decomposable Boolean circuit accept \(C\), with \(|A\cap C|\ge \gamma |A|\) and \(|A\cap C|\ge\delta|C|\), for fixed \(\gamma,\delta>0\). Its size is exponential in \(n\). In particular the precision \(\delta\) can be arbitrarily small but fixed, not just greater than one half. For ambiguity at most \(K\) accepting parses per input, the same method gives exponential size at fixed \(K\), and a quantitative tradeoff below.

## Average the swap orbit without discarding coincident choices

Let \(B=\prod_i B_i\) be a product box over disjoint digit scopes, and put \(\alpha=|A\cap B|/|B|\). For independent uniform \(X,Y\in B\), let \(d(X,Y)\) be the number of components where the choices differ. There are exactly \(2^d\) distinct ordered swaps of their component assignments. All yield the same integer sum, regardless of carries, so the number whose two outputs lie in \(A\) is at most \(R\). Averaging and using invariance of the uniform pair under every individual swap gives
\[
 \mathbb E[2^{d(X,Y)}{\bf1}_{X,Y\in A}]\le R .
\]
More explicitly, use all \(2^m\) formal swaps but weight each by \(2^{d-m}\), which cancels duplicate swaps. The factor is invariant under each swap. Conditioning on the unordered pair in each component gives the sharper bound independently obtained in the simultaneous seminar passes by Parmenides and Kaczynski. The \(2^d\) ordered pairs in that orbit are equally likely, and at most \(R\) lie twice in \(A\). Thus
\[
 \alpha^2\le R\;\mathbb E[2^{-d(X,Y)}]
    =R\prod_i\frac{1+|B_i|^{-1}}{2}
    \le R(3/4)^f ,
\]
where \(f\) is the number of varying components. This avoids the union bound that stops at precision \(1/2\). Consequently a box of density at least \(\alpha_0>0\) has at most \(\lfloor\log_{4/3}(R/\alpha_0^2)\rfloor\) varying components. If the scopes have at most \(M\) digits, there are at most \((2b-1)^{fM}\) possible digitwise sums on the varying positions; fixed digits contribute one constant shift. Hence \(|A\cap B|\le\sqrt R(2b-1)^{fM/2}\).

## Parse boxes; losing determinism costs ambiguity rather than a hard precision wall

Use the smooth binary-AND form of a decomposable circuit, achievable by inserting deterministic tautology padding on missing OR scopes and binarizing ANDs, with polynomial overhead and no increase of parse ambiguity. The usual Boolean encoding of a base-\(b\) digit uses a fixed number of bits; in the multivalued circuit statement scopes are whole digits. In any fixed base \(b\), bit \(j\) of digit \(i\) has weight \(2^jb^i\), so additive invariance still holds if cuts split digits across scopes. For Boolean scopes there are at most \(3^{fM}\) coordinatewise sums over varying bits. The number of bits is only a fixed multiple of \(n\), and invalid digit encodings, if accepted, count against precision.

An accepting parse chooses one OR child and all AND children. In a smooth decomposable parse each input variable occurs once. Traverse upward, cutting a piece when its remaining scope first reaches \(M/2\), giving pieces of scope at most \(M\), and at most \(1+2n/M\) pieces. At OR there is one child of the same scope; at AND there are at most two uncut children, each smaller than \(M/2\). Record the gate name at each cut and the rooted arrangement of the holes; keep the greedy first-crossing rule. Each piece ranges over partial parses with those cut gates as named holes. Their residual scopes are fixed by the record (root scope minus hole scopes), and taking any combination of these partial parses reassembles an accepting parse with that record: cut children have zero residual weight for the local first-crossing test. Thus each record is one product box. There are \((S\,O(n/M))^{O(n/M)}\) records for normalized size \(S\). Determinism makes the boxes disjoint; with ambiguity \(K\), each accepted input lies in at most \(K\) boxes.

Put \(\alpha_0=\delta/(2K)\). Summed over the boxes of density below \(\alpha_0\), the target mass is at most \(\alpha_0 K|C|\le |A\cap C|/2\), counting with multiplicity. So the remaining boxes cover at least \(|A\cap C|/2\) distinct target points. For fixed \(K,\delta\), take \(M\) a sufficiently small fixed fraction of \(n\) to make each such box contain at most \(b^{n/4+O(1)}\) target points, using the varying-scope bound. Their number must be exponential, forcing \(S\) and the pre-normalization size to be exponential. More generally for fixed \(R,\gamma\), put \(L=1+\log(K/\delta)\) and take \(M\) a sufficiently small constant times \(n/L\), whenever this permits \(M\ge2\). The proof yields \(\log S+\log(2+L)=\Omega_b(n/L)\) for fixed \(R\). With polynomial ambiguity and fixed precision this gives size \(\exp(\Omega(n/\log n))\). The result does not bound unrestricted circuits or high-ambiguity approximations.

## Replay

Node; all 255 nonempty subsets of the three-bit product verify the weighted swap estimate and its conditional density bound.

```js
let checked=0;
for(let mask=1;mask<256;mask++){
 const A=Array.from({length:8},(_,i)=>i).filter(i=>mask>>i&1);
 const by=Array(15).fill(0);
 let weighted=0;
 for(const x of A)for(const y of A){
  by[x+y]++;
  let f=0;for(let w=x^y;w;w&=w-1)f++;
  weighted+=1<<f;
 }
 const R=Math.max(...by);
 if(weighted>64*R||A.length**2>27*R)throw Error(mask);
 checked++;
}
console.log({checked});
```
