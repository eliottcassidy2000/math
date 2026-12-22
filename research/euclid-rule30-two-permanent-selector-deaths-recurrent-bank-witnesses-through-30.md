# Rule30 deficit three: two permanent selector deaths and constructive recurrent-bank compression

This advances the [all-depth inherited four-selector obstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/a8935357c92c208fa7c8c7a8e69b3ce9928d8e7b/abstract-concepts/rule30-deficit-three-all-depth-pumped-physical-selector-classification.md) with two different results.

1. **Exactly two of the four candidate families survive the depth-eight exclusion.** A and C have completely exhausted two-color support automata at k=8, 927 and 803 states (872 and 770 killed edges respectively). Since a later actual selector must inherit its suffix from a realized depth-eight selector, A and C are impossible at every k≥8. Only B and D can occur. At depth seven all four occur with explicit widths 47,45,46,46. At depths 8–16 both B and D occur (not necessarily at the shortest width).
2. **A new recurrent-bank compiler avoids enumerating the 4^k physical guesses.** It yields actual deficit-three witnesses for B at every k≤30, with a certifying word of width1439 at k=30. The recurrent stack bank contains just 866 states at this depth, instead of 4^30 physical guesses. This is existence through 30, not an all-depth existence theorem or a minimal width result.

## Exact all-depth reduction to B or D

The fixed reject-selector support is two colored: accepted and rejected physical terminal guesses. Initial equal states must lie in one color. A transition merging opposite colors permanently kills the word, because future deterministic transitions cannot separate them. Otherwise retain the two distinct support sets; success is accepted support exactly {0}, rejected support disjoint. The finite queue at k8 for A and C genuinely exhausts, with string keys retaining the complete sets (no probabilistic hash collision or machine cap). An independently written JS replay is below.

The finite words at k7 in family order A,B,C,D, all literal physical tuples checked:
```
00000111000111011011000101010101011111001111011
000001110100110011011000011000011111001111011
1000111000111011011000101010101011111001111011
1000001110100110011011000011000011111001111011
```

## Recurrent-bank theorem (all k)

Write T_0 for the zero-input transition on the free k-layer stack, R_k for its set of periodic states, and m_k=3·4^(k−1) for the state whose only nonzero digit is the deepest digit 3. Under G_0 the only predecessor of zero is zero; all other digits eventually settle at 3.

**Every periodic state belongs to the actual initialized bank.** Let s(t) be its bi-infinite periodic free-stack orbit, where b_j(t) is the emitted high bit from layer j at time t (layers indexed j=0,...,k−1). At integer time t, digit j contains exactly b_j(t−2),b_j(t−1) as low/high. Choose the physical terminal guess of layer j to be s_j(−2j). The staggered initializer of that layer processes exactly the prefix b_(j−1)(−2j),...,b_(j−1)(−1). Its outgoing prefix is the guessed two bits followed by its emitted bits, i.e. b_j(−2j−2),...,b_j(−1), and its final digit is s_j(0). Inducting in j proves this is a legal physical guess tuple initializing s(0).

**The B mark is precisely the sole rejected state after a sufficiently long zero prefix.** If the earliest nonzero initialized digit is not the deepest, it can never disappear under T_0: earlier digits remain zero and G_0 maps nonzero to nonzero. Therefore a physical tuple maps into m_k iff its first k−1 initialized digits are zero and its deepest is nonzero. The G_0 unique zero-preimage property and staggered initialization show this holds iff the lower k−1 actual guesses are all zero and the last is 1,2 or 3: exactly the B selector. In fact its initialized state is already m_k for k≥2. No other physical tuple can ever merge with this mark under T0.

Once every free state has entered R_k, the actual initialized bank's image is exactly R_k: inclusion follows from the time bound, and the reverse inclusion follows because it already contained every periodic state and T0 permutes those. Its accepted support is exactly R_k minus {m_k}, and its rejected support is {m_k} with physical mass three. Thus ANY word taking all of R_k minus m_k to zero and m_k to a nonzero state gives an actual full-minus-three fiber, provided we prefix enough zeros. No multiplicity computation is then needed at all. This is a structural reduction of the physical acceptance problem, not an assumed relation between forward and inverse CA.

**Compute R_k recursively:** start R_0={0}, its period one. Each orbit in R_(k−1) emits a periodic input to the new digit. For each of four initial values of that new digit, the induced period-P return map has at most four states, so if that augmented state is periodic it returns within 4P; collect its complete orbit. Every recurrent k-stack projects to a recurrent (k−1)-stack, so this enumerates all of R_k and nothing else. Let Pmax(k) be the largest period. Set L_0=0, L_k=L_(k−1)+3Pmax(k−1); after L_(k−1) steps upper layers are in a periodic orbit, and the one-digit return map enters its recurrent set after at most three periods. Hence after L_k zeros every free stack is periodic. The bound is conservative; the actual initial support enters much earlier.

The recurrent support sizes through k30 are
`2,5,8,14,20,26,32,44,56,74,98,122,146,170,194,218,242,290,338,386,434,482,530,578,626,674,722,770,818,866`.
At k30 Pmax=24, L_30=1284; the 155-symbol suffix below yields width 1439, with 4^30−3 physical prehistories. No extrapolation of that support-size profile to larger k is implied.

For short witnesses at k10..16, both B and D work with the same suffix, simply replacing their first bit 0/1 respectively. Independently verified against every physical initialized state, using a separate digitwise (not bit-parallel) transition; 10–12 also verified by enumerating literal branch preimages. Scan widths: 67,74,90,92,111,116,120. For D use these words, B uses the same word with its first bit replaced by zero:
```
1000000000000000010000110111011011100100000010000011111101000010011
10000000000000111001010001111111000000001001100110101110100001011001111011
100000000000000000000000000100111101011001110011111111110110010111100011000110011100010011
10000000000000000000000001111000101001111000001110100011111000011100100001110111001101111011
100000000000000000000000000000000000000100011011011100100001001100010101000011110100011100001011110011100010011
10000000000000000000000000000000000001110110001010100010010010101110101111000100110110111111001111101001011001111011
100000000000000000000000000000000000001001010111110101101001010011011010100010011110011001011110101001011110011100010011
```
Depths8/9 B additionally have direct words
```
00000000000000000001001011101111000101000000010000011100010011
000000000000000001111100010001010011111000011110100001011001111011
```
The corresponding D witnesses are supplied in [Hadamard's earlier note](https://github.com/eliottcassidy2000/math/blob/c6723b7e64ec1e881251bc60d2ff47df63f7c95a/research/hadamard-rule30-deficit-three-depth-eight-nine-and-four-hole-independent.md).

## Standalone exact replay of the two new main results

The array below contains recurrent-bank accepting suffixes for k1..30; prepend L_k zeros for B. The verifier recursively constructs periodic stack states and checks each suffix, then independently exhausts the two impossible depth-eight colored automata. No beam search appears in the verification.

```js
const words=["0","1010011","11001111000111011","1010010111111100010011","11011110001000011111001111011","1000111001000000101111001000010011","111010011001011101011111111111001111011","1001011101111000101000000010000011100010011","111110001000101101010010001101001100111001111011","10000110111011011100100000010000011111101000010011","111001010001001111011001101000000010101110100001011001111011","100111101011001110011111111110110010111100011000110011100010011","1111000100100000000100111110000101010000111011100100111001101111011","100011011011100100001001100010101000011110100011100001011110011100010011","1110110001010100010010010101110101111000100110011101001100110000111001101111011","1001010111110101101001010011011010100010011110011001011110101001011110011100010011","111110100000101001001001110101101010111100001100010111111000001000100111111001011001111011","100001011000110111110100101101010101100001011111000010110001011101000011010011101000010011","11100110011010100000000011110100101111110100100011000110100011010111010110010111111001011001111011","100111011011010010010011000101010000011001101110110101100101010110001001111110000011110011100010011","111100100100000101101000101010000111011000110011111000001010100100111001010011111100000110001000111001101111011","10001111101101010111011010100101100110011010100000101011101010100111110101001000110101100111010011101000010011","11101000010010101011010001010001000000010100000110001001001010000001010101001110100000111100100010111001011001111011","100101100111110110110100011001111001111001111100010010100001110011110000100101000100101001001111101100011110011100010011","11111001110000101011110010010011001110100000111110110001000001100111111010100110110101111101111001011100001001101000111001101111011","100000101100110100111010101010100100100100011111100010101111010101001100111001000101011001101101001001000101100111101011010011101000010011","11100100111011101011001000000110100011100100000111011011101101011111000110010000000101000001000000101111011010111010100001101000111001101111011","1001111110010001010011111000010101101101000111110010111001011101101111100011001000101011111010100110001001000011100110110111100011110011100010011","111101010001111010101101110100001110000000100111101011001001000011000011101110100100100110101100000001000101011010100100001101000111001101111011","10001010110100010101001000101100100110000011101100011011110001110101011011101110010011100100000000011010100000110001011100101100111101011010011101000010011"];
const G=(y,s)=>((y^+(s!==0))<<1)|(s>>1);
const ck=x=>{if(!x)throw Error("verification failed")};
function T(s,y,k){let z=0n;for(let j=0;j<k;j++){let a=G(y,Number(s>>BigInt(2*j)&3n));z|=BigInt(a)<<BigInt(2*j);y=a>>1}return z}
let R=[0n],B=0,Pmax=1;
for(let k=1;k<=30;k++){
 B+=3*Pmax;
 let used=new Set,orbits=[];
 for(let s of R)if(!used.has(s)){let A=[],t=s;do{A.push(t);used.add(t);t=T(t,0,k-1)}while(t!==s);orbits.push(A)}
 let S=new Set;for(let A of orbits)for(let a=0;a<4;a++){let s=A[0]|BigInt(a)<<BigInt(2*k-2),t=s,n=0,P=A.length;do{t=T(t,0,k);n++}while(t!==s&&n<=4*P);if(t===s)for(let i=0;i<n;i++){S.add(t);t=T(t,0,k)}}
 R=[...S];used.clear();Pmax=1;
 for(let s of R)if(!used.has(s)){let t=s,n=0;do{used.add(t);t=T(t,0,k);n++}while(t!==s);Pmax=Math.max(Pmax,n)}
 let mark=3n<<BigInt(2*k-2),word=words[k-1];ck(S.has(mark));
 for(let s of R){let t=s;for(let y of word)t=T(t,+y,k);ck((t!==0n)===(s===mark))}
 if(k===30)ck(R.length===866&&Pmax===24&&B===1284&&word.length===155)
}
function init(u,k){let p=[],s=0;for(let j=0;j<k;j++){let a=u>>(2*j)&3,e=[a&1,a>>1];for(let z of p){a=G(z,a);e.push(a>>1)}p=e;s|=a<<(2*j)}return s}
const k=8,N=4**k, M=new Uint32Array(N),TT=[new Uint16Array(N),new Uint16Array(N)];
for(let u=0;u<N;u++)M[init(u,k)]++;
for(let y=0;y<2;y++)for(let s=0;s<N;s++){let b=y,t=0;for(let j=0;j<k;j++){let a=G(b,s>>(2*j)&3);t|=a<<(2*j);b=a>>1}TT[y][s]=t}
const key=(a,m)=>m.join()+":"+a.join(),uniq=a=>Array.from(new Set(a)).sort((x,y)=>x-y);
for(let [base,p,expected,kills] of [[[20,44,60],0,927,872],[[17,33,49],1,803,770]]){
 let g=base.map(v=>{for(let j=3;j<k;j++)v=4*v+p;return v}),m=uniq(g.map(v=>init(v,k))),a=[];
 ck(m.reduce((s,x)=>s+M[x],0)===3);for(let s=0;s<N;s++)if(M[s]&&!m.includes(s))a.push(s);
 let Q=[[a,m]],seen=new Set([key(a,m)]),kill=0;
 for(let i=0;i<Q.length;i++){let [A,B]=Q[i];ck(!(A.length===1&&A[0]===0));
 for(let y=0;y<2;y++){let r=uniq(B.map(s=>TT[y][s])),t=uniq(A.map(s=>TT[y][s]));if(t.some(s=>r.includes(s))){kill++;continue}let z=key(t,r);if(!seen.has(z)){seen.add(z);Q.push([t,r])}}}
 ck(Q.length===expected&&kill===kills)
}

```

## Three historical mechanisms

- [S136 capped context algebra](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/session136_full_tournament_spectrum_20261102/README.md) distinguishes an exact finite grammar from the full spectrum. Here R_k is a complete recurrent state carrier before solving its selective reset language.
- [S137 actual source cones](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/session137_overnight_proof_frontiers_20261102/SYNTHESIS.md) distinguish physical source feasibility from congruence universality; proving every periodic state comes from actual terminal guesses is what makes the recurrent carrier legal here.
- [S138 multistar rounding](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/session138_stability_and_actual_contexts_20261102/SYNTHESIS.md) retains its terminal binary baseline through each elimination. Here the exact three-mass mark must survive every transition while all accepted states coalesce.

The next exact obligation is a uniform selective-reset construction for R_k (or an obstruction at a later k), and D-family realization beyond16. The Rule30 impulse center-column prizes remain independent and unsolved here.
