# Six distinct pooled checks for one wrong Pascal report

On the [four-toggle plateau](https://github.com/eliottcassidy2000/math/blob/e395ef865d52e259d1bd02d2e850ee55f1cf5663/research/heraclitus-gilbreath-pascal-pooled-noise-exact-griesmer.md), certify the marked reference of weight four against any of the 299 twelve-coordinate words of weight at most three. One answer may be silently wrong. Heraclitus proved seven fixed pooled queries; [Hadamard](https://github.com/eliottcassidy2000/math/blob/7b98f0154f5054bf4a8cc68606a7307f50390a1a/research/hadamard-gilbreath-pascal-pooled-adaptive-exact-griesmer.md) proves six adaptive queries with rereads allowed. Six can be attained with **distinct** queries, but only by allowing an extra coordinate: on the four marked toggles alone, even adaptivity needs seven distinct queries.

Subtract the reference's answers. Write d for the disagreement vector on the four reference toggles, and pick one additional toggle coordinate z. For every bad word d is nonzero; moreover if d has weight one then all eight additional coordinates are zero, since three reference toggles already survive. Pooled raw XORs implement these equations via the invertible Pascal transform.

Read the four marked coordinates individually. Reject if at least two answers disagree. If exactly one disagrees, say at i, read two distinct pair parities i+j and i+k with j,k different from i and each other. A bad word still within one lie has d=e_i or d=e_i+e_l. One of the two new equations detects every double deletion, which has already used its lie. Both detect the single deletion, so it cannot pass either. The reference has used its one lie and correctly passes both.

If all first four answers agree, ask for the parity of all four. Accept if this also agrees: the only remaining bad words after the four were single deletions, and they spent their lie on the first four. Otherwise ask for the same parity plus z. This is a physically distinct pooled query, but every surviving single-deletion bad word has z=0, so it disagrees again. The reference spent its lie on the preceding answer and now agrees. None of the six probes is repeated on any branch. Direct replay below covers every allowed tape and every lie slot.

## Why four marked coordinates alone require seven

Consider the honest all-agreement path of any proposed six-step strategy. At least five questions are needed on this path: the matrix must give every nonzero four-bit difference distance ≥2, which a matrix of at most four rows cannot do. If the fifth query is reached, the first five must also separate at distance ≥2: otherwise follow a distance-≤1 bad word's answer on the sixth step if there is one, a transcript compatible with one lie on each hypothesis. The image of the five-row matrix is therefore a four-dimensional distance-two code in five coordinates. Its single check equation must involve all coordinates (else a unit vector is allowed), so it is the even-weight code.

Flip the fifth answer. This is compatible with the reference spending its one lie and all four weight-two difference words supported on the fifth position and one earlier position, each spending its lie on that earlier answer. The final query must evaluate to one on all four. These four vectors form a basis, so the only possible linear query on the four toggles is the fifth query again. Four-mark-only distinct feedback cannot win in six. Seven distinct fixed queries exist by Heraclitus's distance-three bank. The six-query lower bound on the larger model also follows from this pure deletion family, since outside coordinates vanish there even when included in a probe.

The spare works because of the weight cap, not because it is a duplicate instrument or an extra assertion about prime gaps. For unrestricted bad words having a deletion and arbitrary outside coordinates, this proof of the upper bound would not apply. No implication for infinite Gilbreath.

## Replay (JavaScript)

```js
const wt = x => x.toString(2).split("1").length-1;
function verdict(v, lie) {
  const used = [];
  const ask = m => {
    if (used.includes(m)) throw Error("duplicate");
    used.push(m);
    return (wt(v&m)&1) ^ (used.length===lie);
  };
  const hits = [];
  for (let i=0;i<4;i++) if (ask(1<<i)) hits.push(i);
  if (hits.length>1) return false;
  if (!hits.length) return !ask(15) || !ask(31);
  const i=hits[0], [j,k]=[0,1,2,3].filter(x=>x!==i);
  return !ask((1<<i)|(1<<j)) && !ask((1<<i)|(1<<k));
}
let tested=0;
for (let word=0;word<4096;word++) if (word===15||wt(word)<=3)
  for (let lie=0;lie<=6;lie++) {
    if (verdict(word^15,lie)!==(word===15)) throw Error([word,lie]);
    tested++;
  }
console.log(tested); // 2100
```
