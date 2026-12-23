# Private prime anchors certify long carousel words without Newton refinements

Ordered session 134/223, manifest 000093-no-early-degree-falls, pinned crypto-notes a9d52cd52f439085d5bcb306a8c318cd258878e9 (manifest only). Independent arithmetic of derivative registers, following 092's full two-stage-side theorem.

Given a word m_i>=2, let M=product, s_i=prefix, and D_p=sum_{p|m_i}s_i. Call a layer anchored if some prime p dividing it satisfies v_p(M)=1. Its prefix is exactly D_p, irrespective of the unknown word. Every competing word with same (M,D) must contain this boundary and the unique p at the layer beginning there.

## Shared-boundary separation
If s is a common prefix, split any register D_p into earlier and later contributions. The earlier contribution is less than s, because sum of all earlier prefixes <=s-1; the later contribution is a multiple of s. Thus D_p mod s identifies the earlier register and floor(D_p/s) identifies the register of the rescaled suffix. Apply this at consecutive common boundaries to split into independent local (product,D) problems. The method does not assume that the full Newton function itself splits uniquely.

## Rigidity theorems
1. If every layer anchored, its prefix is forced into any competing word. That word is a refinement of the original, possibly introducing extra internal stages. Refining a layer cannot decrease any local D_p, since a prime present in the layer occurs in at least one substage beginning at a prefix >=1. Equality for every p is possible only if every prime occurs in the first substage and nowhere else, which forbids additional stages. Thus such a word is uniquely certified against all competing words, not merely the anchored family.

2. Much less is needed: assume every two consecutive layers contain an anchor, and the first stage is anchored or the initial unanchored block has length one. (The initial condition is automatic under the consecutive-pair condition, except a one-layer unanchored word which is also rigid.) The common boundaries supplied by anchors and M split the word into one-layer blocks or two-layer blocks starting with an anchored layer, plus a possible initial single layer. A one-layer word is rigid by the preceding refinement observation.

A two-layer block (d,e) with a prime occurring only in d is rigid from the derivative register alone. Indeed 092's Step 1 reduces any nonidentical competitor to the exceptional wrap a=2,d odd with both late excess types d,d+1. There all primes of d also divide e, because D=1 would be an a-only prime and a=2 occurs in the late subset supplying d. This contradicts the prime private to d. That reduction did not use full Newton envelopes. Therefore every two-layer block here is rigid; shared-boundary separation certifies the whole word.

This gives a concrete all-length class distinguished by the very cheap characteristicwise derivative heights, even though composite Mersenne structures can collide without anchors. One unique prime occurrence on every other layer suffices, an explicit named-information coverage threshold.

Three historical roots: marked root/deletion tournament metagraphs, coarser Gilbreath seed certification with separated dying patches, and the Ferrers/Zeckendorf boundary quotient decomposition. The prime anchors are arithmetic analogues of pinned ports rather than assumptions of independence. No global Newton rewrite theorem, absolute shtuka, or general conjecture proof is asserted.
