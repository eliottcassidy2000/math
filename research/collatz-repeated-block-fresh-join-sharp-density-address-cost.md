# Repeated-block fresh Collatz joins cost a doubly exponential address

In the [ordered many-arm construction](https://github.com/eliottcassidy2000/math/blob/db6ee2de8d276d38a24d8efd3fa18b351ca0f37f/research/collatz-rational-parity-loops-and-ordered-many-arm-first-joins.md), fix a growing block W of length ℓ with o odd steps, rotated to have growing prefixes. Write A=3^o, D=2^ℓ, θ=log₂(A/D), and j_k=floor(kθ)+1. Fix the short arm W^k followed by j_k halvings; condition on its terminal m being in the required residue class mod A^k. Consider the union of longer **fresh** arms of the same block, using the same m and whichever ordering of the two start heights is prescribed.

The exact density in that conditioned terminal progression is the sum, over the prefix-free minimal eligible longer classes, of **A^(−(l−k))**. If l_* is the earliest eligible longer arm, the density lies between **A^(−(l_*−k)) and A^(−(l_*−k))/(1−1/A)**. The ratio of bounds is a constant at most 3/2, so the first compatible marked length controls the density sharply up to that factor.

For any triple-free repeated word (no 111 across a block boundary), this construction is **doubly exponentially sparse in the short forward ascent length N=kℓ**, uniformly over W. This rules out using *only these same-block, same-terminal families* to cover all triple-free survivor classes. It says nothing about other inverse words or shorter fresh joins not given by W.

## Address cost and existence of the density

The shared residue condition from the two arm formulae is exactly

    j_l − j_k ≡ 0 mod P,  where P=2·3^(ok−1).

For freshness require j_l>j_k. Equal cooling lengths in this construction share the entire short word as a suffix; the longer arm reaches the short seed on the same growing track, not by merging through a different incoming edge later. For distinct cooling lengths, the cited theorem establishes the actual marked meeting and the first strict drop for all sufficiently large m in the class. Also the limiting start ratios 2^{j_l−lθ} and 2^{j_k−kθ} are distinct by irrationality of θ; for each fixed l their ordering therefore applies except at finitely many m. Each eligible l selects exactly one class mod A^l, contained in the k-class. Two such classes are nested or disjoint. Discard later classes contained in an earlier accepted class for the purpose of computing density.

The use of an infinite union needs a check. In the affine fixed-point notation of the many-arm proof, the longer arm satisfies
`d n_l+b ≡ 0 mod D^l`, where d=A−D, and `n_l/m<2+O(1/m)` with an **absolute-in-l** additive error at most |b|/d. For all m greater than a fixed bound, d n_l+b is positive and at most 2dm+|b|. Thus a genuine longer arm with m≤X has l=O(log X), on either sign rail. Truncating the class union below any fixed L gives only O(log X) possible remaining classes up to X, and their upper density is bounded by the geometric sum of their fractions; the O(1) errors per residue class are negligible. The same bound handles finite exceptional m where the ratio ordering has not stabilized. It follows that the prefix-free sum is the exact natural density. Since n_k is a positive affine function of m on the k-class, the relative density is also exact within the corresponding short-arm seed progression. Relative to only the dyadic W^k parity cylinder, multiply by the additional factor 2^(−j_k) needed to make the k-landing divisible by 2^j_k.

## Uniform triple-free obstruction and examples

Fresh compatibility forces j_l−j_k≥P, hence θ(l−k)>P−1. A periodically triple-free word has o/ℓ≤2/3, so θ/o≤log₂3−3/2=γ. Thus the number of extra ternary digits obeys

    o(l−k) > (P−1)/γ = ((2/3)·3^(ok)−1)/γ.

Here 3^(ok)>2^N by growth. Combining this with the upper density bound gives exp(−c·2^N) for an absolute c>0. Even conditioning on the original short-arm terminal class does not remove that loss.

The first eligible l with the **short seed higher** is as follows. This is the direction that gives a smaller long-arm rival to a prescribed short-arm seed.

| Growing block | Short k | First longer l | Extra ternary digits |
|---|---:|---:|---:|
| 110 | 1 | 37 | 72 |
| 110 | 2 | 320 | 636 |
| 110 | 3 | 2864 | 5722 |
| 11011011010 | 1 | 15391 | 107730 |

The replay derives j_l exactly from the binary length of 3^(ol), so there is no numerical rounding at near-integer logarithms. [The shared forward/reverse compiler](https://github.com/eliottcassidy2000/math/blob/5434484a08de019efdd764c98a0ce23dd64d4908/research/collatz-shared-ternary-cylinder-forward-reverse-census.md) allows different reverse words and is not subject to this same-block bound. Structural links: [shorter versus later crossing](https://github.com/eliottcassidy2000/math/blob/4b3d6e3df6782221339089a872abd2cc8453dd5b/research/gilbreath-dyadic-first-hit-and-rejoin-consecutive-prime-witnesses.md) protects the time mark; [marked subgroup quotient](https://github.com/eliottcassidy2000/math/blob/b7a2396bf1ca8ae86cd7ad0789a4ec389720c764/research/gilbreath-cyclic-lucas-adaptive-subgroup-and-erasure-stabilizer.md) motivates the prefix-free compatible classes; [guarded phase rarity versus actual hits](https://github.com/eliottcassidy2000/math/blob/29ab7219bf88d334db87ce0a8020f0ee7624a440/research/littlewood-gilbreath-thirteen-site-guard-raw-versus-conditioned.md) explains why the extra denominator must be kept. This is a negative coverage result for a specified approach, not a proof of Collatz.

~~~js

function first(L,o,k,limit){
 const A=3n**BigInt(o),ak=A**BigInt(k),Bk=ak.toString(2).length,jk=Bk-L*k,P=2*Number(ak/3n);
 let x=ak,lo=null,hi=null;
 for(let t=k+1;t<=limit;t++){
  x*=A;const b=x.toString(2).length,j=b-L*t;
  if(j<=jk||(j-jk)%P)continue;
  const shortHigher=(1n<<BigInt(Bk))*x>(1n<<BigInt(b))*ak;
  const v=[t,j-jk,o*(t-k)];
  if(shortHigher&&!hi)hi=v;if(!shortHigher&&!lo)lo=v;if(lo&&hi)break;
 }
 return [P,lo,hi];
}
const got=[first(3,2,1,40),first(3,2,2,325),first(3,2,3,2870),first(11,7,1,15400)];
if(JSON.stringify(got)!=='[[6,[36,6,70],[37,6,72]],[54,[318,54,632],[320,54,636]],[486,[2861,486,5716],[2864,486,5722]],[1458,[15390,1458,107723],[15391,1458,107730]]]')throw Error(JSON.stringify(got));

~~~
