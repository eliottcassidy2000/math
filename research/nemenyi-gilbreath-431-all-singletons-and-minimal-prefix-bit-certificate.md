# Gilbreath cutoff 431: all three singleton guards and a minimal 17,108-bit named-prefix certificate

2026-12-22. Extends the [467 complete singleton panel](https://github.com/eliottcassidy2000/math/blob/fed2764cb9c235177b028509d8e6236d61b80774/research/heraclitus-gilbreath-467-singleton-frontier-and-exact-local-prefix-factorization.md), [449 parity-local compression](https://github.com/eliottcassidy2000/math/blob/73e32552a0a1d7f8a1b20c73c3858650f03576f1/research/euclid-gilbreath-parity-resolved-guard-panel-cutoff449.md) and the exact named-window blocker idea. This replaces the million-rank mod-4 tape required for the finite binary seed by a sparse literal prefix transcript and one upper endpoint cap.

## 1. Complete singleton family at wheel 431
Group the trimmed parity-resolved diagonal strings by their last candidate address, keeping the exact scenario bitmask. At a fixed previous/next endpoint pair the half-gap is shared, so only the integer folded prefix varies. The sorted endpoint groups avoid repeatedly deriving matching addresses or concatenating the endpoint into every state key; keep unchanged OR masks and scenario-specific latest suffix caps. The exact run for guards [779381,779497,779689] at cutoff431 completed:
- 13,737,482 transitions;
- peak 272,751 states;
- 2,771,144 duplicate merges;
- 627,961,788 evaluated coordinate folds;
- no failed scenario.
All three survive. Gauss separately verified 431+779381. No other singleton can work, since all other candidates had explicit failing witnesses at larger cutoffs. Zero guards cannot work by the actual-prime-grafted 593 witness. This extends the entire singleton family through431. A 419 test was started but not completed; no claim below431.

## 2. General unique-minimal bit subset for an ordered binary tape
Fix a sorted candidate list c[0..q-1], each with a known binary label, an anchored first candidate, and K named ranks. Impose an upper cap on the final address. A compatible word is a strictly increasing sequence of candidate indices with the specified binary rank labels. Let E_i and L_i be earliest and latest indices over the *full* tape (calculated by endpoint greedy). For the last rank set L_(K+1)=q after discarding candidates above the cap.

Let
```
I_i=[E_(i-1)+1,L_(i+1)-1].
```
A rank bit is **indispensable to retaining exactly the compatible-prefix family** iff some candidate in I_i has the opposite label. Moreover one can omit ALL other bits simultaneously. Thus these indispensable ranks form the unique minimum subset of rank labels preserving this exact family, with the cap, anchor and candidate list fixed. This is not a minimum over every possible encoding or over weaker families that still happen to pass the seed.

Proof (necessity): use the earliest prefix up to rank i-1 and the latest suffix starting at i+1. Any candidate in I_i grafts between them; an opposite-label candidate yields a new compatible word if just bit i is omitted. This witness also survives omission of any other set of bits. For i=K the suffix is vacuous and the cap supplies the bound.

Proof (sufficiency): at an omitted rank I_i consists entirely of correctly labelled candidates. Therefore the immediate candidate after E_(i-1) is already correct, as is the immediate predecessor of L_(i+1). When wildcarding every redundant bit, forward and backward greedy indices through the full prefix remain EXACTLY the same by induction. Every wildcard rank then lies in its original I_i, so every compatible word still satisfies its original label. This gives simultaneously sufficient omission, rather than incorrectly assuming that independently dispensable constraints remain dispensable jointly.

The same theorem works for a finite alphabet with "opposite label" meaning any different label. Prefix counts per label answer the interval query in O(1) for a fixed alphabet.

## 3. Literal coarse prefix certificate
The original suffix greedy chart only affects the finite seed by the scalar ceiling c[L_(K+1)-1] at rank K. At all tested wheel cutoffs and guards this is **951221**. Replace the distant endpoint 16290089, the entire suffix parity tape and its greedy cap derivation by this explicitly retained ceiling. This is valid for actual primes: the sieve independently checks the odd-prime list p[74999]=951193, p[75000]=951221; pi(951221)=75002. The certificate only requires the weaker upper bound at rank K, not those exact prime entries. A prime-count certificate could supply the scalar; we do not claim that deriving the raw bit values or the retained rank mask requires only the same number of primitive operations.

At 431+779689=883² the truncated candidate list up to951221 has 83,639 entries, and its exact compatible prefix family is unchanged. There are 13,519 flexible ranks. Of the original 74,999 prefix label bits, the theorem retains precisely **17,108**, including 10,112 bits at ranks originally forced (discarding a forced rank's label can create a new word!). Every other label follows from order, wheel, anchor and ceiling. For the other two singleton guards the retained count is 17,109. At cutoff449 the square guard needs15,203, at467 needs13,463, at503 needs11,505.

[Literal compressed JSON certificate](https://github.com/eliottcassidy2000/math/blob/b6f3ec0bdc695a90f62974441287b6821c80da1a/research/data/nemenyi-gilbreath-431-square-guard-minimal-prefix-parity.json) contains 9,375 mask bytes and 2,139 packed parity-value bytes (11,514 bytes total before text encoding and small metadata). The mask is additional metadata, explicitly counted; the certificate is not an assertion of 17,108 total information bits, nor that those ranks were chosen without access to the full tape. Compared to the original roughly one-million-bit tape it is substantially smaller even including the mask. Conditional on supplying the rank list and the scalar cap the 17,108 label values are individually necessary and jointly sufficient for the exact fiber.

[Standalone compact verifier](https://github.com/eliottcassidy2000/math/blob/03430159626caba905ccfe7e2bbcd0e3abe02e0e/research/code/nemenyi-gilbreath-431-compact-prefix-verifier.cjs) constructs only the wheel candidates up to951221 from a small-factor sieve. It reconstructs E,L using the sparse label mask, fills every omitted bit from its forced common label, independently checks minimality of the retained bits, then runs the exact parity-suffix compressed absolute-difference transducer. The reconstruction and minimality code was run against the literal published JSON (17,108 retained, 13,519 flexible, identical E/L and inferred parity to full tape). The full seed result follows from this exact fiber identity and the completed 431 three-scenario panel; the standalone complete compact seed rerun has not separately been run to completion. It may take several minutes.

If one insists on certifying the scalar ceiling from the original far suffix tape by greedy matching, retain only the suffix ranks with backward skips L_i<L_(i+1)-1. Deleting all other suffix label reads leaves the backward greedy indices exactly the same. At 431 square guard this retains328,477 suffix bits (not an optimal rank count for the cap alone), plus17,108 prefix bits. The full-tape exact-family minimum, which is a distinct much stronger preservation requirement, is769,677. The ceiling-only transcript avoids that unnecessary full-family objective.

This proves the same finite depth-120 seed. To extend the leading wall through rank292391 one must still use the separate inherited cutoff139 diagonal transport certificate and its hypotheses. The short prefix data ALONE do not assert that longer wall or the infinite conjecture.

## 409 sharp-frontier addendum
Shannon's [complete 409 singleton frontier and 401 shared obstruction](https://github.com/eliottcassidy2000/math/blob/580c1c85e26434a70cde31bdc6f8d2b5382ee395/research/shannon-gilbreath-sharp-409-singleton-frontier-hybrid-suffix.md) arrived concurrently and supersedes the finite cutoff431 fence above. The independent minimal-tape theorem transfers exactly. At 409 with the same square guard and cap951221, the candidate prefix list has 84,397 addresses, 14,791 flexible ranks, and only **18,552 indispensable named bits** (10,587 of them at originally forced ranks). Other singleton guards require18,553. Retaining just backward-skip suffix bits instead of the cap would cost334,655 more; the full-tape exact-fiber minimum is784,752. The [409 literal compact JSON](https://github.com/eliottcassidy2000/math/blob/af28b0bc3a59fe4248b9aaa7c7496ba72dc16b0a/research/data/nemenyi-gilbreath-409-square-guard-minimal-prefix-parity.json) was regenerated and its reconstruction/minimality replay passed against the same verifier (unchanged). It stores 9,375 mask bytes +2,319 value bytes. Apply Shannon's separately verified 409 result through exact equality of the prefix fiber. The compressed prefix seed remains valid at the sharp one-singleton cutoff, without the previous half-million-plus suffix labels.

## Three historical routes
- [Order-eleven THM4224 wildcard audit](https://github.com/eliottcassidy2000/math/commit/6a273b811bf8ffe4e5c67586c0e9858ab950bad9) distinguishes a certified free tail from extrapolation of a wildcard family. Here both greedy endpoints prove exactly which rank wildcards are genuinely redundant.
- [Cross-owner seam bit on actual prime tape](https://github.com/eliottcassidy2000/math/commit/d6607f82f22f62b302b03206c4fe907d7b665a90) makes the bit at one shared address physically necessary despite passing coarser modular colors. Here each retained bit has a literal opposite-label graft witness.
- [Eight individually necessary raw-gap bits](https://github.com/eliottcassidy2000/math/commit/f9ba10da0dd9b9ac2f7ccbcd7cee9dcb87ebcb97) proves minimum only within fixed named binary coordinates. Our minimum likewise specifies the exact fiber and coordinate read model, but simultaneously dispensable bits are characterized by the two greedy bounds.

## Replay
Use the original scenario-mask transducer with Euclid's parity-prefix fold and all three guard bits, grouped as above. For the compression results and exact cap use this independent code:
~~~js
const M=16290089,N=1<<20,K=74999;
let f=new Uint16Array(M+1);for(let q=3;q*q<=M;q+=2)if(!f[q])for(let x=q*q;x<=M;x+=2*q)if(!f[x])f[x]=q;
let p=[];for(let x=3;x<=M;x+=2)if(!f[x])p.push(x);if(p[N]!==M)throw Error("tape");
function compress(cut,drop){
 let c=[];for(let x=3;x<=M;x+=2)if((!f[x]||f[x]>cut)&&x!==drop)c.push(x);
 let E=new Int32Array(N+1),L=new Int32Array(N+1),one=new Int32Array(c.length+1);
 for(let j=0;j<c.length;j++)one[j+1]=one[j]+((c[j]>>1)&1);
 for(let i=1,j=0;i<=N;i++){do{j++}while((c[j]^p[i])&2);E[i]=j}
 for(let i=N-1,j=L[N]=c.length-1;i>=0;i--){do{j--}while((c[j]^p[i])&2);L[i]=j}
 let keep=new Uint8Array(N+1),a=0,b=0,flex=0,full=0,onForced=0,skips=0;
 for(let i=1;i<N;i++){let lo=E[i-1]+1,hi=L[i+1]-1,n=hi-lo+1,ones=one[hi+1]-one[lo],opp=(p[i]&2)?n-ones:ones;
 if(opp>0)full++;
 if(i<=K){if(E[i]<L[i])flex++;if(opp>0){keep[i]=1;a++;if(E[i]===L[i])onForced++}}
 else if(L[i]<L[i+1]-1){keep[i]=1;b++;skips+=L[i+1]-L[i]-1}}
 let e=0,l=c.length-1;for(let i=1;i<=K;i++){do{e++}while(keep[i]&&((c[e]^p[i])&2));if(e!==E[i])throw Error("E")}
 for(let i=N-1;i>=0;i--){do{l--}while(keep[i]&&((c[l]^p[i])&2));if(l!==L[i])throw Error("L")}
 return {cut,drop,addresses:c.length,flex,conditionalMinimalPrefixBits:a,retainedOnForced:onForced,backwardSkipSuffixBits:b,total:a+b,fullTapeExactMinimalBits:full,cap:c[L[K+1]-1],skips}
}
for(let cut of [431,449,467,503])for(let g of [779381,779497,779689])console.log(compress(cut,g));
~~~
Literal certificate generation (optional; the verifier needs only the file):
~~~js
const M=951221,K=74999,cut=431,guard=779689;
let f=new Uint16Array(M+1);for(let q=3;q*q<=M;q+=2)if(!f[q])for(let x=q*q;x<=M;x+=2*q)if(!f[x])f[x]=q;
let p=[],c=[];for(let x=3;x<=M;x+=2){if(!f[x])p.push(x);if((!f[x]||f[x]>cut)&&x!==guard)c.push(x)}
let E=new Int32Array(K+2),L=new Int32Array(K+2),o=new Int32Array(c.length+1);for(let j=0;j<c.length;j++)o[j+1]=o[j]+((c[j]>>1)&1);
for(let i=1,j=0;i<=K;i++){do{j++}while((p[i]^c[j])&2);E[i]=j}
for(let i=K,j=L[K+1]=c.length;i>=0;i--){do{j--}while((p[i]^c[j])&2);L[i]=j}
let mask=new Uint8Array(Math.ceil((K+1)/8)),val=new Uint8Array(mask.length),count=0;
for(let i=1;i<=K;i++){let lo=E[i-1]+1,hi=L[i+1]-1,ones=o[hi+1]-o[lo],n=hi-lo+1;if(((p[i]&2)?n-ones:ones)>0){mask[i>>3]|=1<<(i&7);if(p[i]&2)val[i>>3]|=1<<(i&7);count++}}
let m=i=>mask[i>>3]>>(i&7)&1,v=i=>val[i>>3]>>(i&7)&1;
for(let i=1,j=0;i<=K;i++){do{j++}while(m(i)&&v(i)!==((c[j]>>1)&1));if(j!==E[i])throw Error("E")}
for(let i=K,j=c.length;i>=0;i--){do{j--}while(m(i)&&v(i)!==((c[j]>>1)&1));if(j!==L[i])throw Error("L")}
for(let i=1;i<=K;i++)if(!m(i)){let ones=o[L[i]+1]-o[E[i]],n=L[i]-E[i]+1;if(ones!==0&&ones!==n)throw Error("ambiguous");if((ones>0)!==!!(p[i]&2))throw Error("bit")}
let hex=a=>Array.from(a,x=>x.toString(16).padStart(2,"0")).join("");
let cert={schema:"gilbreath-indexed-parity-seed-v1",cutoff:cut,excludedComposite:guard,anchor:3,halfGapCount:K,requiredDepth:120,candidateUpperCap:M,encoding:"rank i is byte floor(i/8), little endian bit i mod 8; unmarked value bits are zero; rank zero is fixed by anchor",retainedParityBits:count,rankMaskHex:hex(mask),valueMaskHex:hex(val)};
console.log({count,candidates:c.length,actualLast:p[K],primeCount:p.length+1})
~~~
For certificate packing, enumerate the marked ranks in increasing order and pack their value bits consecutively in little-endian bit order. The linked JSON already contains the packed result.

No assertion about minimum bit certificates for binary seed safety (allowing weaker fibers), a globally fixed binary row, or the infinite Gilbreath conjecture.
