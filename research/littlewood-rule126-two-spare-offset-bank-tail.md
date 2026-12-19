# Two spare Rule 126 reads leave the cost unchanged

This concerns the **local weighted error envelope** for the fixed public Rule 126 orbit's asymptotic fit, not the actual sequence error, Rule 30, or primes. Start from [the one-spare analysis](https://github.com/eliottcassidy2000/math/blob/70872446d564dcce500d27fd0cb4dfcd59f2093f/research/rule126-optimal-one-spare-read-all-outliers.md). For a bank of offsets B, and q shared reads left after two explanations each designate e outliers, the limiting cost is

    H_q(B) = max over q-sets S in B of min over triples T in S of G(T),
    G(T) = sum over v in T of r^v / product over w in T, w != v, of |v-w|.

Use the same 1.63203 < r < 1.63205. At two spare reads, q=5 and |B|=2e+5. With e=1, the minimum is **exactly the one-spare constant** G({2,3,8}) = 2.99107… . The full seven-offset family is

    {0,1,2,3,8,a,b},   a and b distinct nonnegative integers outside the core,
    at least one of a,b belongs to J={5,6,7,9,10,11}.

Thus there are infinitely many optimal fixed-offset banks. The oldest offset need not lie in a bounded search window. With max B ≤12 there are 27: at most 12 there are 8 eligible extras and 2 not in J, so choose(8,2)−choose(2,2)=27. Within each optimum, every shared set admits the named triple or a strictly cheaper one, and at least one shared set has the named triple as its strict minimum.

## Proof of the unbounded tail

Normalize min B=0 (a common translation scales the cost by a power of r). Below 13 the exact interval replay below checks all 924 seven-offset banks. For max B=M≥13, every triple containing M costs at least r^M/M² ≥ r^13/169 > G({2,3,8}); the ratio grows since r(M/(M+1))²>1. Adjoin M to each four-set of the other six reads. To have cost at most the named constant, each such four-set must admit a sufficiently cheap triple *not* using M. This is exactly the one-spare optimality test on the six. Conversely, if the remaining six pass it, every five-set of the seven contains at least four of those six and passes. The active four-set plus M gives equality with the same triple. This gives necessity and sufficiency for arbitrarily large M without a depth-uniform limit exchange.

## All fixed outlier counts

At fixed e≥1 let s=2e−2. Shift any of the seven-offset optimal banks up by s and prepend 0,…,s−1. These are precisely the optimizers of the limiting fixed-offset objective, with cost r^s G({2,3,8}).

For necessity, removing zero and translating the tail down by its smallest offset a≥1 gives a lower bound of r^a times the preceding optimum for H_5. Equality at r times the preceding optimum forces a=1 and an optimal tail, even in the intermediate stages with an odd total read count. For sufficiency, consider a five-set containing the new zero. If the initial consecutive run is 0,…,t−1 with t<5, move that run one step right into its first hole. This maps the five-set to one in the old tail. Every corresponding triple cost weakly increases: gaps within either block are unchanged, cross-block gaps shrink, and all moved r-weights increase. If the set is precisely {0,…,4}, the triple {0,1,4} already costs strictly less than the seed optimum. An active five-set from the tail stays active, so equality holds. The argument is an extension of the shared-four-set induction to five, and proves no claim about finite-depth optimizers over bank offsets that are themselves allowed to grow with depth.

## Exact rational interval replay

Each evaluation is monotone in r. Bounds use the exponential weights at the rational endpoints to certify strict inequalities. The one-spare family is also replayed on max ≤12; the same maximal-offset argument with a worst triple of the five, or the linked result, supplies its unrestricted classification.

~~~js
const B=100000n,L=163203n,U=163205n;
function* C(A,k,s=0,p=[]){if(!k){yield p;return}for(let i=s;i<=A.length-k;i++)yield* C(A,k-1,i+1,[...p,A[i]])}
function G(A,r){const [k,j,i]=A.map(BigInt),a=i-j,b=j-k,c=i-k;
return [b*r**i+a*r**k*B**(i-k)+c*r**j*B**(i-j),a*b*c*B**i]}
const gt=([a,b],[c,d])=>a*d>b*c;
const sig="2,3,8", lo=G([2,3,8],L), hi=G([2,3,8],U);
function classify(A,q){let floor=false,upper=true,strict=false;for(const S of C(A,q)){
 const T=[...C(S,3)], id=t=>t.join()===sig, more=t=>gt(G(t,L),hi),less=t=>gt(lo,G(t,U));
 if(T.every(more))strict=true;
 if(T.every(t=>id(t)||more(t))&&T.some(id))floor=true;
 if(!T.some(t=>id(t)||less(t)))upper=false;
}
if(strict)return false;
if(!floor||!upper)throw Error("unresolved "+A);
return true;
}
const rng=Array.from({length:12},(_,i)=>i+1), J=[5,6,7,9,10,11];
let six=0,seven=0;
for (const A of C(rng,5)){const yes=[1,2,3,8].every(x=>A.includes(x))&&J.includes(A.find(x=>![1,2,3,8].includes(x)));if(classify([0,...A],4)!==yes)throw Error("six "+A);six+=+yes;}
for (const A of C(rng,6)){const yes=[1,2,3,8].every(x=>A.includes(x))&&A.some(x=>J.includes(x));if(classify([0,...A],5)!==yes)throw Error("seven "+A);seven+=+yes;}
if(!gt([L**13n,169n*B**13n],hi)||!gt(G([2,3,8],L),G([0,1,4],U)))throw Error("tail or prefix");
console.log({six,seven});
~~~
