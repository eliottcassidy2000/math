# The last anchor can read its asymmetric carry

The [module-valued anchor rung](gauss-chan-pak-companion-bands-and-module-valued-rung.md) opens an ordinary gap by retaining just h=H(U) and f=F_2(U). Here is a distinct *terminal* attachment. Place U after all old vertices. Every old non-anchor vertex beats U; every vertex in U beats just the last old anchor a among old vertices. Keep all previous arcs. If (A,O,E,P) is the previous anchor state, the new exact Hamilton count is

    h A + f (O+E+P).

In particular after a positive gap it is hA+fP, not a multiple of the exposed count A+P. The attached tournament is strong whenever the preceding anchor chain is strong: a can get to a different old vertex, which reaches U, and every vertex of U reaches a.

## Proof

Any cycle crossing the new cut must leave U into a, so all cross cycles meet a and at most one can be in an odd-cycle packing. If there is none, the count contribution is h(A+2E+P). A cross cycle extends a nonempty open backward run by one return edge to a, following a directed path on a nonempty subset of U. The unsigned subset-path/complement weight is f; the parity difference is zero by the signed convolution proved in the [module-valued rung](gauss-chan-pak-companion-bands-and-module-valued-rung.md). Excluding the empty subset leaves even weight f/2−h and odd weight f/2. Thus zero-only runs of previous odd and even length contribute fO and (f−2h)E respectively. For a previous positive run the old gap already balances parity, so nonempty subsets contribute (f−h)P. Adding the four terms proves the terminal formula.

With a transitive U of size r, (h,f)=(1,2^r). If gcd(A,P)=1, then the old count H=A+P and new count A+2^r P satisfy

    gcd(H,A+2^r P)=gcd(H,2^r−1).

For example, the strong prefix with one gap of size two has H=5; the terminal attachment of a two-vertex transitive U gives 17. A generic positive-gap rung would have multiplied the exposed count. This terminal read does not break a divisor that already divides both marked registers, and no repeatable return of the terminal module into the four-state grammar is claimed.

Among seven-site modules with the same F_2, the count differences must be multiples of six: F_2≡−H mod 3 by the parity of the odd-cycle polynomial, and all H are odd. Thus flat terminal slopes at one fixed order cannot fill the missing residues by themselves. The quantitative density target needs genuinely different retained carries or another attachment.

## Finite audit

Literal subset-DP verified the terminal identity on **499** boards. The transitive-gap-only chain gives 9328 distinct counts at most 65,536. A separate finite search allowed arbitrary compositions of transitive nonempty gaps and the following small nontransitive literal modules (plus optional one terminal nontransitive module after at least two ordinary gap steps). It found 12,460 distinct counts, with an 11-value consecutive odd run from 57,915 to 57,935, but many holes remain; it is not an all-order attainability theorem.

```js
const bank=[{"a":[4,1,2],"h":3,"f":12},{"a":[8,1,3,6],"h":5,"f":32},{"a":[8,1,11,2],"h":3,"f":24},{"a":[16,1,19,7,10],"h":9,"f":84},{"a":[16,1,3,23,6],"h":5,"f":64},{"a":[16,17,3,7,12],"h":11,"f":100},{"a":[16,1,19,23,2],"h":3,"f":48},{"a":[8,17,3,6,13],"h":13,"f":104},{"a":[24,17,3,6,12],"h":15,"f":120},{"a":[8,17,3,22,5],"h":15,"f":108}];
```

The following search uses [the same module transfer](gauss-chan-pak-companion-bands-and-module-valued-rung.md). Pruning at 65,536 is valid for the ordinary moves since the Hamilton count never decreases, and the terminal map is at least the old count when f≥2h (always true). To reproduce the finite reached set:

```js
const M=65536,Q=[[[1,0,0,0],0]],out=new Set(),seen=new Set();
while(Q.length){
 const [st,depth]=Q.pop(),[A,O,E,P]=st,H=A+2*E+P,S=A+O+E+P;
 const key=st.join();
 if(H>M||seen.has(key))continue;seen.add(key);out.add(H);
 const z=[H,A+E,O,P];if(z[0]+2*z[2]+z[3]<=M)Q.push([z,depth+1]);
 for(let f=2;H+f*S<=M;f*=2)Q.push([[H,0,0,f*S],depth+1]);
 for(const {h,f} of bank){
   if(h*H+f*S<=M)Q.push([[h*H,0,0,f*S],depth+1]);
   if(depth>=2&&h*A+f*(S-A)<=M)out.add(h*A+f*(S-A));
 }
}
console.log(seen.size,out.size);
```

The target is the exact Chan–Pak spectrum as stated by [Chan and Pak, Conjecture 6.2](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17), not merely a residue class. The result identifies one place where the scalar is insufficient to price a real attachment, and shows which asymmetric carry restores the exact count.

## The terminal read in the three-count quotient

[Riemann's three-count state](https://github.com/eliottcassidy2000/math/blob/a9f6ef25da0ad1867921657025ce722f13190cf4/research/riemann-chan-pak-anchor-the-minimal-three-count-quotient.md) records the actual count x and the counts y,z after one and two empty gaps. Directly from the zero-gap recurrence,

    A=z−y−x,     O+E+P=(y−A)/2.

So the terminal module reads (f/2)y+(h−f/2)(z−y−x). Since f=2h+P_2(U), the last coefficient is −P_2(U)/2. This is a literal negative correction in the observed three-count coordinates even though all graph counts in the four-state transfer are nonnegative. It prices the asymmetric carry without demanding a new independent register or an illicit negative tournament.
