# Robust maximal counterexamples to Conjecture 16 with O(m log²m/log log m) rank

2026-12-22. This amplifies the [saturated arithmetic XOR gadget](https://github.com/eliottcassidy2000/math/blob/31e9200d52bdbc0a1c159c7833a143ad8c94b746/research/nemenyi-davenport-conjecture16-xor-gadget-arbitrary-graph-maximal-refutation.md). Hardy's recursive bank and Parmenides's additive-field evaluation route motivate reducing not just the final read count but the number of actual XOR operations. We obtain the following uniform asymptotic bound: for all sufficiently large m, there is a sequence in C4^d of length 3d+m with exactly 2^m zero subsets, all nonzero ones minimal and pairwise intersecting, with d=O(m log²m/log log m). Moreover a single marked bank of O(m) DISTINCT actual physical positions has Ω(m) simultaneous 1's for ANY pair of nonzero masks. Hence the contact geometry remains maximal even with a fixed positive fraction of that bank unread.

This is an improvement to the size of the published [Conjecture 16](https://www.combinatorics.org/ojs/index.php/eljc/article/download/v18i1p133/pdf/#page=8) counterexamples, not a numbered Erdős problem or priority claim.

## 1. Additive evaluation in the right basis

Choose q=2^s minimally so s q/4≥m, so q=O(m/s), s=Θ(log m). Let k=ceil(m/s)≤q/4. For sufficiently large m at least the first two coefficients have s unrestricted bits. Let V_j span the first j elements of any fixed binary basis of F_q, and S_j(X)=product_{v in V_j}(X+v). These are additive polynomials: S_0=X and S_{j+1}=S_j²+S_j(b_j) S_j, by splitting the bigger subspace into two cosets. The nonzero constant S_j(b_j) follows from b_j outside V_j.

For i with binary expansion i=Σ2^j ε_j put B_i=Π S_j^ε_j. These are monic polynomials of degree i. Encode the m bits as coefficients of f=Σ_{i<k} c_i B_i, padding only the last coefficient with zero. At a node representing an affine coset of V_j, write f=f_0+S_{j-1} f_1 in this basis; S_{j-1} is constant on each of the two child cosets. Thus computing actual evaluation values recursively uses O(q s) field additions and fixed-constant field multiplications, no variable multiplication and no basis conversion. Each level has at most q coefficient combinations. This elementary additive FFT is the same basis principle used by [Lin–Chung–Han](https://arxiv.org/abs/1404.3458).

## 2. Four Russians saves a log log factor in actual physical XOR gates

Any fixed linear map F2^s→F2^h with h=O(s) has an XOR circuit with O(s²/log s) gates. Partition the s inputs into blocks of t=floor(log2 s) bits, precompute all nonzero subset sums in each block (at most 2^t per block, by removing one set bit recursively), then form each output by XORing at most ceil(s/t) precomputed forms. Total cost ≤ceil(s/t)(2^t+h), proving the bound. Intermediate wires equal to zero or to another existing form are never regenerated. This argument is purely binary and applies to fixed multiplication by ANY field constant, not just special normal bases.

The field encoder therefore uses O(q s³/log s)=O(m log²m/log log m) XOR gates. It also applies to the inner bank below, adding only O(q s²/log s) gates. Start with m independent standard C4 basis atoms. Each genuine two-input XOR is realized by the four-coordinate, twelve-new-slot arithmetic graft, whose completion is unique on every existing zero subset; identifying a zero wire or reusing an existing read entails no new graft. Hence the dimension d=m+4g is as claimed and count is exactly 2^m, not just a lower bound.

## 3. Robust common-support property, with distinct physical reads

At a field evaluation site want a set T⊂F2^s* of nonzero covectors with |T|≤64s and every two nonzero messages read 1 simultaneously at least 3s times. For all sufficiently large s with q≥512s, obtain this by the following deterministic greedy potential. Initially give each ordered nonzero pair (u,v) weight one; halve its weight every time a read hits both. For distinct u,v there are q/4 hitting covectors, and for equal u=v there are q/2. After fewer than 64s distinct choices each pair still has ≥q/8 available hits, so the average over as-yet-unused covectors reduces total weight by a factor ≤15/16. Choose a covector achieving that bound. After 64s choices the total weight ≤4^s(15/16)^(64s)<2^(-3s), since 2 log 2+64 log(15/16)<-3 log 2. Thus every pair has at least 3s hits. This is an explicit finite greedy algorithm, not a claim of fast search. For finitely many small s one may instead use all nonzero covectors; asymptotic statement only.

Two nonzero input polynomials each have at most k−1 roots, so share ≥q−2k+2≥q/2+2 nonzero sites. Read the T covectors at every site. Literally ≥3s(q−2k+2) reads are simultaneously 1. Distinct covectors at a site are different linear forms on messages. Different sites never produce equal nonzero forms either, as the unrestricted constant and linear coefficients already make (f(a),f(b)) surjective for a≠b (B_0=1,B_1=X). Thus all these reads occur at DISTINCT actual physical positions of the compiled sequence. The marked bank has 64sq=O(m) slots and every pair intersects in at least a 3/128 fraction of it. This includes a word paired with itself. If nonzero mask U contained another nonzero mask V properly, U+V and V would be disjoint, contradicting the just-proved property. Every nonzero mask is therefore an atom, and maximum disjoint packing is one. No claim that arbitrary puncturing of the underlying arithmetic sequence preserves saturation: the robustness is about observing the marked support bank.

## 4. Historical routes

- [December graded planar-branch Smith evaluation code](https://github.com/eliottcassidy2000/math/commit/2d4fae22bf5d3864ea388bfb36b10f22159ad53e): exact named support at an evaluation level, not just a rank count. Here two simultaneous nonzero supports are forced by a degree budget.
- [July Babai–Cameron odd switching-class score-parity coset](https://github.com/eliottcassidy2000/math/commit/22a781f67bf0cd3e98b70a77ba9171978e86cbf2): preserving the named equivariant binary labels is essential; the current field recursion similarly fixes the entire marked coordinate register before quotienting.
- [October Heegner-7/Collatz cycle, F8 trace and Klein quartic](https://github.com/eliottcassidy2000/math/commit/c42f14f379eef85a28a30b89f17155387429c78d): the field F8 underlying an actual trace computation is also the smallest s=3 nontrivial two-polynomial evaluation frame below. The trace alone would not carry the full simultaneous support; no implication for Collatz descent.

## 5. Independent small-field replay

The following tests a simpler inner bank (all singleton and two-coordinate XOR forms); these also hit every nonzero pair, but do not give the robust asymptotic constant above. The replay uses ordinary per-output constant multiplication rather than Four Russians, and checks the evaluation basis on every input basis vector. It counts distinct genuine XOR forms, and exhausts every nonzero pair at m=4 and m=12 (8,386,680 pairs in total). For m=1024 the simpler compiler uses 50,883 gates versus 523,776 for the complete graph gate system. This is an independent finite verification of the base additive encoder, not a numerical proof of the asymptotic gate or robustness theorem.

```js

function compile(s,mod,k=2**(s-1)){
 const q=2**s,m=k*s, mul=(a,b)=>{let z=0;while(b){if(b&1)z^=a;b>>=1;a<<=1;if(a&q)a^=mod}return z};
 // S_j(x) = product over V_j of (x+v); q small for replay.
 const S=(j,x)=>{let z=1;for(let v=0;v<2**j;v++)z=mul(z,x^v);return z};
 const all=new Set(Array.from({length:m},(_,i)=>1n<<BigInt(i))), gates=[];
 function xor(a,b){let c=a^b;if(c&&!all.has(c)){if(!a||!b||a===b)throw Error("nontrivial");all.add(c);gates.push([a,b,c])}return c}
 function scale(c,w){return Array.from({length:s},(_,i)=>{let z=0n;for(let j=0;j<s;j++)if(mul(c,1<<j)>>i&1)z=xor(z,w[j]);return z})}
 function add(v,w){return v.map((a,i)=>xor(a,w[i]))}
 let coeff=Array.from({length:q},(_,i)=>Array.from({length:s},(_,j)=>i<k?1n<<BigInt(i*s+j):0n)), ev=[];
 function walk(j,a,w){if(!j){ev[a]=w[0];return}let h=2**(j-1),L=w.slice(0,h),R=w.slice(h);for(let x of [a,a^h]){let c=S(j-1,x);walk(j-1,x,L.map((l,i)=>add(l,scale(c,R[i]))))}}
 walk(s,0,coeff);
 let reads=[];for(let w of ev){reads.push(...w);for(let i=0;i<s;i++)for(let j=i+1;j<s;j++)reads.push(xor(w[i],w[j]))}
 for(let i=0;i<k;i++)for(let j=0;j<s;j++)for(let a=0;a<q;a++){let v=1<<j;for(let h=0;h<s;h++)if(i>>h&1)v=mul(v,S(h,a));let actual=ev[a].reduce((z,w,h)=>z+(Number(w>>BigInt(i*s+j)&1n)<<h),0);if(v!==actual)throw Error("evaluation")}
 let pairs=0;
 if(m<=12){function parity(n){let v=0;while(n){n&=n-1n;v^=1}return v}let B=[];for(let x=1;x<2**m;x++){let z=0n;for(let i=0;i<reads.length;i++)if(parity(reads[i]&BigInt(x)))z|=1n<<BigInt(i);B.push(z)}for(let i=0;i<B.length;i++)for(let j=0;j<=i;j++){if(!(B[i]&B[j]))throw Error("disjoint");pairs++}}
 return {s,m,gates:gates.length,d:m+4*gates.length,length:4*m+12*gates.length,complete:m*(m-1)/2,pairs,reads:reads.length};
}
const out=[[2,7],[3,11],[4,19],[5,37],[6,67],[7,131],[8,283]].map(([s,p])=>compile(s,p));console.log(out);
```
