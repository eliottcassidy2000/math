# One ternary gap reads two switches in the 66-gap dual-lift catalog

Work in the eight groups of 40 words from the [dual-mod-19 gap decoder](https://github.com/eliottcassidy2000/math/blob/967f692c0aabfaab5e1620825c74d2c4869bf0ba/research/weil-gilbreath-cap-seven-14-mark-synchronized-gap-decoder.md). The group (the two possible base-wheel phases and the span) is trusted. A query requests the full value of one named gap. Rereads are allowed and at most e replies may be wrong. The target is the entire integer word, not which CRT lift is used and not prime adjacency.

Let B denote the original reduced Rule 90 input and H the named 14 support. If one of these is available it is trusted. The sharp worst-case budgets are:

| Trusted additional data | Fixed bank for all eight groups | Fixed after group known, all receipts | Adaptive after group and receipt known |
|---|---:|---:|---:|
| Neither | 8(2e+1) | 5(2e+1) | 5(e+1)+e |
| B only | 6(2e+1) | 3(2e+1) | 3(e+1)+e |
| H only | 4(2e+1) | 3(2e+1) | 3(e+1)+e |
| Both | 0 | 0 | 0 |

For example, with one error and no trusted bit string, the budgets are 24 fixed, 15 group-specific fixed, and 11 adaptive. Knowing either B or H drops the group-specific adaptive budget to 7, but H saves two more universal fixed gap addresses than B.

## Exact conflict geometry

A conflict support is the set of gap indices where two words disagree. If an observation is trusted, only pairs giving the same observation are compared. Here are the inclusion-minimal supports, in zero-based indices; a hyphen joins the two indices of one support.

| Orientation (first phase in group key) | B trusted | H trusted |
|---|---|---|
| Starts 113... | 7-8, 42-43, 51-52 | 8-9, 56-57, 60-61 |
| Starts 356... | 13-14, 22-23, 57-58 | 4-5, 8-9, 56-57 |

Without a trusted bit string the minimal supports are exactly the union of that orientation's two lists. These statements are replayed below. In the first orientation, gap 8 distinguishes all three allowed pairs of choices for the first two offset switches: its values are 14, 6, 10. In the reflected orientation, gap 57 is the corresponding three-valued read. Treating all gap queries as binary switch reads overstates the complexity.

For the fixed bounds, the sum of read multiplicities on each conflict support must be at least 2e+1, equivalently all pairs have disjoint error balls. Without the trusted strings, each orientation has four disjoint edges and one two-edge path. The path costs 2e+1, attained by concentrating all its reads at the center. Their union over orientations has six disjoint edges and two such paths. With B only there are six disjoint edges in the union, and with H only there are four. This also counts the optimal fixed universal banks: respectively (2e+2)^6, (2e+2)^6, and (2e+2)^4, since a disjoint pair can split its 2e+1 reads arbitrarily. The path's optimal multiplicities are forced.

For the adaptive upper bounds, pick the noiseless optimal group-specific bank of k addresses. Read each e+1 times; whenever one symbol has e+1 votes it is certified. For each unfinished address keep reading until some symbol has e+1 votes. The number of extra reads at the address equals the number of reports not matching the truth at termination, so their sum is at most e. This argument works for the three-valued gap too.

For sharpness, in each case the replay finds a central word with k neighbors whose conflict supports relative to that word are pairwise disjoint. In the trusted cases all these neighbors are in the same receipt. Follow reports of the central word until just before the last of those k supports gets its (e+1)st query. Every other support already has at least e+1 queries. At the last support, give the selected neighbor's reply for the next e queries in that support, while still giving central replies outside it. Both hypotheses remain possible until a further query in the last support. Thus that support costs 2e+1 and the others cost at least e+1. This is a named-support version of [Euclid's trusted-depth-four lower bound](https://github.com/eliottcassidy2000/abstract-structures/blob/cd90956c68a53f1cd5358813e67eba3587a0fd68/abstract-concepts/gilbreath-cap-seven-68-integer-tail-seven-mark-recovery.md#if-e-side-reports-can-be-wrong), not an appeal to a binary alphabet.

Three separate mechanisms matter: the [marked bridge-erasure geometry](https://github.com/eliottcassidy2000/math/blob/5319e8950e7b0be6469996bea07daed1ea9efdd5/research/heraclitus-gold32-bridge-erasure-hamming-face-law.md) requires sharing an actual address; the [one-extra-pair synthetic repair](https://github.com/eliottcassidy2000/math/blob/839f463051ca86d09e7ef48734be387360f81ac6/research/euler-gilbreath-one-extra-pair-panel-linear-noise.md) motivates keeping the joint read but has a different continuous-noise objective; and the [length-68 support quotient](https://github.com/eliottcassidy2000/math/blob/45892f41fc96120feed0363fa79c0705a8672bcf/research/nemenyi-gilbreath-68-gap-fourteen-support-quotient.md) motivates comparing projected fibers instead of identifying B with H. The new result is exact for admissible dual-lift groups, while occurrence of those groups as long actual consecutive-prime runs is separate.

## Replay

Append this to the code in the dual-mod-19 decoder linked above. Its groups object contains the eight named offset catalogs.
```js
function check(L,k){
const G=L.map(w=>w.slice(1).map((x,i)=>x-w[i]));
const pairs=(f)=>{const H=new Set();for(let i=0;i<G.length;i++)for(let j=0;j<i;j++){
 const X=G[i],Y=G[j];if(!X.every((g,k)=>f(g)===f(Y[k])))continue;
 let b=0n;for(let t=0;t<X.length;t++)if(X[t]!==Y[t])b|=1n<<BigInt(t);H.add(b);}
 const U=[...H];return U.filter(b=>!U.some(c=>c!==b&&(b&c)===c)).map(b=>Array.from({length:66},(_,i)=>i).filter(i=>b>>BigInt(i)&1n).join(',')).sort((a,b)=>parseInt(a)-parseInt(b)).join('|');
};
const a=k.startsWith("113");
const expected=a?[
"7,8|8,9|42,43|51,52|56,57|60,61","7,8|42,43|51,52","8,9|56,57|60,61"
]:["4,5|8,9|13,14|22,23|56,57|57,58","13,14|22,23|57,58","4,5|8,9|56,57"];
const common=(parts)=>G.some(X=>parts.every(pair=>G.some(Y=>{
 const D=X.map((g,i)=>g!==Y[i]?i:-1).filter(i=>i>=0).join(',');
 return D===pair;
})));
for(const [j,f] of [g=>0,g=>g%8===6,g=>g===14].entries()){
 if(pairs(f)!==expected[j])throw Error("conflict "+k+":"+j);
 // For j=1,2 such witnesses share the trusted receipt automatically.
 const disjoint=(j===0?(a?"7,8|42,43|51,52|56,57|60,61":"4,5|8,9|13,14|22,23|57,58"):expected[j]).split('|');
 if(!common(disjoint))throw Error("central "+k+":"+j);
}
const t=a?8:57;
if(new Set(G.map(w=>w[t])).size!==3)throw Error("ternary "+k);
}
for(const [k,L] of Object.entries(groups))check(L,k);
```
