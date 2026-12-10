# An interleaved binary tournament word covers the 3/7 bank at every precision

[Hardy's interleaved suffix construction](https://github.com/eliottcassidy2000/math/blob/5ef29eaeff57ecf5a97007ec6aa6a762257faf6f/05-knowledge/results/hardy_interleaved_suffix_exponential_count_family_20261210.md) is injective on rooted states, but its cyclic letter sends both coordinates to multiples of 3. In fact each cyclic letter adds a factor of 3 to the entire state. Among length-n binary words, at most Σ_{k<a} binom(n,k) can have a scalar completion not divisible by 3^a. Exact integer injectivity in the state does not imply modular spread.

Replace both letters by six-vertex suffixes of odd Hamilton counts prime to 3 and 7. The result is still an injective binary code, and its one fixed strong completion attains every simultaneous prescription modulo 3^a and 7^b. Moreover in **each** prescribed residue class the family supplies Ω_{a,b}(X^η) distinct actual counts up to X, where η=log(2)/(2 log(1088))>0. This is separate from the 19-clock finite seed menu and does not settle exact Chan–Pak coverage.

## The two letters and their literal realization

Begin at the rooted transitive triple (D,U)=(1,4), with the auxiliary E=0 slot reset after each suffix. For each letter apply Hardy's two singleton grafts, then append an ordered six-vertex suffix keeping the current root. A transitive six-tournament has (H,P₂)=(1,64), since every subset has exactly one path. The second suffix is Euler's board with masks [28,53,56,50,32,1], with (H,P₂)=(23,272); see the literal [six-vertex suffix and path DP](https://github.com/eliottcassidy2000/math/blob/fc6d83d0c11cf267fe3efd9332efd2932d39f9fb/05-knowledge/results/cauchy_chan_pak_3_7_hole_two_suffix_repair_20261210.md). Thus the two matrices on column states are

    A = [[1,2],[128,128]],     B = [[23,46],[544,544]].

Each letter costs eight vertices. For positive input ratio U/D the graft ratio factor (2+2U/D)/(1+2U/D) is strictly between 1 and 2. The output ratio ranges of A and B are therefore disjoint: (64,128) and (272/23,544/23). The last bit is recovered from the ratio and its invertible rational matrix can then be stripped. All words of a fixed length have distinct rooted states. Finish with two singleton grafts for the literal strong count L(v)=D+2U (the one-graft readout is not used). In particular every scalar here is odd. Both matrices are units at 3 and 7, with determinants −128 and −2·23·272.

## Seven letters for the first digits, three positive return loops for all higher digits

The mod-21 state orbit from (1,4) consists of 192 states, and all 21 values of L occur. Indeed the following are witnesses for residues 0 through 20 in order, with 0 meaning A and 1 meaning B, and with letters applied chronologically:

    00, 00010, 100, 01, 101, 001, 11, 01000, 0, empty,
    011, 00101, 000010, 00100, 0000100, 0010, 000, 10001, 1111, 1, 010.

The mod-3 states are exactly {(1,1),(0,1),(0,2),(2,2)}: B≡2A mod 3 and A cycles through those four states from the seed. The mod-7 state is always nonzero by invertibility. The three positive return loops used below are

    C=(B²A²)^8,     P=A^48,     Q=B^12.

They are all identity modulo 21. Reading the normalized first variations through L gives the exact rows

    L(C−I)/3 ≡ (1,1) mod 3,
    L(P−I)/7 ≡ (0,3) mod 7,
    L(Q−I)/7 ≡ (1,6) mod 7.

The first row is nonzero on all four ternary states. The last two rows are independent over F₇, hence at least one is nonzero on the current 7-state. These are integer matrix differences, not formal inverses.

For p odd and G≡I mod p, if L(G−I)v/p is a unit, exponentiating G in its one positive word direction gives all next digits: (G^(p^r)−I)/p^(r+1)≡(G−I)/p mod p, and the residue of the state modulo p stays fixed. Starting at a base witness, choose the exponent of C modulo 3^(a−1) to attain the required ternary output. Impose at the same time that this exponent is 0 mod 7^(b−1), so the other output is preserved at its requested precision. Next choose P or Q according to the unit row and use the reversed CRT requirements. Exponents can be taken nonnegative and less than 3^(a−1)7^(b−1); all steps are actual suffix words. This proves the two-prime lifting result and gives O(3^a7^b) letters for a witness.

## A polynomial count inside every one of those classes

Fix m=3^a7^b and a desired class. Start with all length-n words. For each current state modulo 21, a bounded positive bridge returns it to the initial state modulo 21: on the finite orbit each generator is a permutation, and its inverse is a positive power there. This does not assert return at deeper precision. Run the preceding lifting procedure using the actual digits of that prefix. The possible correcting suffix words form a finite set depending only on m (and can be bounded using the displayed O(m) length). Pigeonhole a fixed correcting suffix for a constant fraction of the 2^n prefixes. Its matrix is rationally invertible, so the resulting states, all with L in the desired residue class, are still distinct.

For the second scalar reading, append T=A^(48·3^(a−1)7^(b−1)) before the same strong completion. The loop T is identity modulo m by the return congruence and the binomial lift above, so both readings L(v), L(Tv) lie in the chosen class. They are independent linear forms over Q: A has two real eigenvalues of opposite signs and different magnitudes, so A and any positive power have exactly the same left eigenlines, and L A=(257,258) is not proportional to L. Hence the ordered pair of readings distinguishes all these states. At least one of the two scalar sets has cardinality ≫_m 2^(n/2). Both have height ≤C_m·1088^n by the largest row sum of A or B and bounded correction length. This proves the lower bound in every fixed congruence class; it does not say the same for m growing arbitrarily rapidly with height.

## Three fresh archive transfers
- [July mod-12 bicycle law](https://github.com/eliottcassidy2000/math/commit/e51c36214b9e81e388472a2101332bf5f7b83071): close the base by a small exact residue check, then use the recurrence to extend it, not a numerical fit.
- [October finite transfer certificate audit](https://github.com/eliottcassidy2000/math/commit/777a38d857c631087c6b58ee80ee9dd69f550696): validate the actual small witness minors before promoting a finite table. Here the two 7-rows are explicitly independent.
- [November two-port positivity confinement](https://github.com/eliottcassidy2000/math/commit/3ac606f8f681e246dec40b14a81363013b942582): keep operations in the realizable positive cone; inverse matrices here prove word decoding, while lifting and bridge construction use positive words only.

The distinction in Fermat's hidden-label census between a scalar reading and an underlying integral state prompted both the cyclic-letter counterexample and the two-reading height argument.

Exact matrix and base-orbit replay:
```js
const A=[1,2,128,128],B=[23,46,544,544],I=[1,0,0,1];
const mod=(x,q)=>(x%q+q)%q;
const mm=(x,y,q)=>[x[0]*y[0]+x[1]*y[2],x[0]*y[1]+x[1]*y[3],x[2]*y[0]+x[3]*y[2],x[2]*y[1]+x[3]*y[3]].map(t=>mod(t,q));
function pow(x,n,q){let z=I;while(n){if(n%2)z=mm(z,x,q);x=mm(x,x,q);n=Math.floor(n/2);}return z;}
const mv=(m,[d,u],q)=>[mod(m[0]*d+m[1]*u,q),mod(m[2]*d+m[3]*u,q)];
const states=[[1,4]],seen=new Set(["1,4"]);
for(let i=0;i<states.length;i++)for(const X of [A,B]){
 const v=mv(X,states[i],21),key=v.join();if(!seen.has(key)){seen.add(key);states.push(v);}
}
if(states.length!==192||new Set(states.map(([d,u])=>(d+2*u)%21)).size!==21)throw Error("base");
const C=pow(mm(pow(B,2,441),pow(A,2,441),441),8,441);
const P=pow(A,48,441),Q=pow(B,12,441);
for(const X of [C,P,Q])if(X.some((v,i)=>mod(v-I[i],21)))throw Error("return");
function row(X,p){
 const d=X.map((v,i)=>mod(v-I[i],441)/p);
 return [mod(d[0]+2*d[2],p),mod(d[1]+2*d[3],p)];
}
if(JSON.stringify([row(C,3),row(P,7),row(Q,7)])!=="[[1,1],[0,3],[1,6]]")throw Error("slope");
```
