# Second available dyadic inflation bit: marked three-cycle cancellations and small repeat cutoff

Let T be a tournament, inflate its vertex i to a transitive fiber of size t_i=2^k u_i, with k≥3 and u_i positive. Let all cycle counts below be counts of actual simple directed cycles (rotation removed; cycles need not be odd unless specifically stated).

Define for a named vertex i:
- B_i: unordered pairs of cycles whose intersection is exactly {i}.
- M_i: such pairs having mixed length parity.
- T_i: unordered triples of cycles meeting only at i, i.e. each pair intersects exactly in {i}.
- P_i: unordered triples of cycles whose intersection graph is a path of length two, each nonempty pair intersection being a singleton at one of two distinct joints, and one of those joints being i.
- Q_i: unordered pairs of cycles whose intersection is exactly {i,j} for some j≠i.
- c_i: directed triangles through i.

**Theorem.**
```
(H(T[t_i])−1)/2^(k+3)
 ≡ Σ_i u_i [5 B_i + 2(M_i + T_i + P_i + Q_i + c_i)] (mod 4).
```
For uniform t_i=2^k u, this simplifies further:
```
(H−1)/2^(k+3) ≡ u [B + 2(M + T_star + c_3)] (mod 4),
```
where B is the number of unordered cycle pairs intersecting in exactly one site, M the mixed-length-parity portion of B, T_star the number of unordered cycle triples sharing exactly one common site and otherwise disjoint, and c_3 the base directed triangle count. This is a base-only formula, not a repeated-word polynomial to be empirically reconstructed. It includes the previously established [first seam bit](https://github.com/eliottcassidy2000/math/commit/17f5d4aacd00cd5d1a76ae9d5655f41971fe9675). All formulas are at a fixed 2-adic precision; not a general Hamilton-value coverage result.

## Run expansion two bits beyond the sharp fence
Compress a Hamilton path into a directed base word with no equal adjacent labels, all labels occurring, run counts r_i. Each contributes ∏A(t_i,r_i), with A(t,r)=r!S(t,r)=Σ_j(−1)^(r−j)binom(r,j)j^t. The exact 2-adic baseline b_r=(−2)^(r−1) sums to one over full-support words, as shown in the previous source using I+2A=J+skew on induced subsets and inclusion-exclusion.

Modulo 2^(k+5), even j vanish and for odd j,
j^(2^k u)≡1+2^(k+2)u (j^4−1)/16.
(This follows by binomial expansion of j⁴ and k≥3, so quadratic correction terms vanish.) Thus A≡b_r+2^(k+2)u d_r, with d_r the r-th finite difference of the odd-j function (j^4−1)/16 and zero at even j. We have d1=d2=0,d3=5,d4=−20≡4 mod8. Products of two corrections vanish, so use exactly one marked corrected fiber i, and let e=Σ_(j≠i)(r_j−1). Baseline weight outside i is (−2)^e. Only e=0,1,2 can contribute.

- e=0: internal return blocks at i are disjoint, free permutation orbit (r_i−1)!, so r_i≥5 vanishes mod8, r_i=4 vanishes by d4 and orbit factor. Only r_i=3 contributes. Divide the two-block swap multiplicity by 2: its exact integer stock is W_i/2=Σ_{C∩D={i}} H(T−((C∪D)\{i})). Thus the mod4 term is 5B_i+2D_i, where D_i counts choices of C,D meeting only at i and a third odd cycle in the complement retaining i. OCF mod4 is essential: replacing the complementary H by one at this precision loses D_i.
- e=1: one other label j repeats twice. The internal blocks at i are distinct, since duplicated blocks could only be singleton j, which would require i→j→i. As above r_i≥4 vanish; r_i=3 yields 2V_ij mod4, where V_ij is the count of such directed base words divided by the two distinct i-block swaps.
- e=2: r_i≥4 cannot contribute. To see this, if the two extra visits create duplicate blocks at all, the repeats can only be two identical length-two blocks on the two other doubled labels; no identical singleton i→j→i is legal. Thus orbit size is at least (r_i−1)!/2, even for r_i≥5; r_i=4 is killed by d4. For r_i=3 the only odd-orbit case is two identical length-two returns, precisely a directed triangle through i repeated twice. Exterior paths on the complement with i retained are odd by Rédei. This contributes 2c_i mod4. Repeating a single other label three times cannot yield identical legal interior blocks.

These prove the intermediate expression Σ_i u_i[5B_i+2(D_i+Σ_j V_ij+c_i)] mod4. Now remove the repeated-word count completely.

## Four cases for the two j visits and cancellation of D_i
For a word counted by V_ij, cut at the three occurrences of i. The two internal returns are unordered, and the outer prefix and suffix glue through i into one exterior path. Separate the following mutually exclusive cases; all residual ordinary Hamilton path counts are odd by Rédei.

1. Both j visits in the same internal return: excise the j→…→j segment. The two remaining simple i-cycles meet only at i; one contains j. The excised third cycle meets their union exactly at j. This is one P_i motif with the other joint j. Conversely split the designated return at j and insert the third cycle; exterior complementary path arbitrary.
2. Both j visits in the exterior: glue the exterior at i then excise the j-cycle. If that cycle avoids i it is disjoint from the two i-cycles, and the residual path retains i and j. If it contains i it meets the two i-cycles at i only; the residual path retains j, then restores the i-cycle location by inserting the j-cycle. Every motif has an odd exterior count. Summing over j, a disjoint third cycle contributes its length modulo 2, canceling precisely the corresponding D_i term (D_i counts it iff odd). A third cycle through i contributes its length minus one; adding its D_i indicator (length parity) gives one, independent of length. Each unordered triple centered at i has three choices of designated third cycle, hence net one, T_i.
3. One j in each internal return: the two simple i-cycles intersect exactly at {i,j}. Delete their union except i for an arbitrary residual Hamilton path. Each such pair contributes once for its unique other joint j. Summation gives Q_i.
4. One j in one internal return and one in the exterior: the two i-cycles meet only at i; j belongs to precisely one of them. The residual path must retain i **and j**, not merely the unmarked complement. This is an ordinary induced tournament Hamilton path and has odd count. For a fixed pair C,D, summing all possible j contributes |C|+|D|−2 mod2, exactly the mixed-length indicator. Summation gives M_i.

Thus D_i+Σ_j V_ij ≡ T_i+P_i+Q_i+M_i mod2. Substitution proves the claimed local formula. In the uniform case, P_i and Q_i each have exactly two joints, so their sum over i is even; Σ_i c_i=3c_3. The other motifs have unique common mark, proving the simplification. The separate marked terms cannot be canceled before weighting unequal u_i.

## Exact independent replay
The compressed-word modular DP evaluates actual weights A(t,r) by surjection inclusion-exclusion and counts base words with allowed run transitions. It uses only a valuation lower bound for pruning. The independent motif counter enumerates all directed simple cycles with minimum vertex anchored, groups by support keeping exact counts, then uses literal pair and triple intersections. 2332 comparisons: {"3":16,"4":128,"5":2048,"6":60,"7":60,"8":20} by base order, equal and unequal t_i multiples of 8. Every prediction agrees, including seven- and eight-site bases where the third-cycle terms can actually appear.
```javascript
function adj(n,m){let A=Array.from({length:n},()=>Array(n).fill(0)),p=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){let b=m>>p++&1;A[i][j]=b;A[j][i]=1-b}return A}function B(A){let n=A.length,out=[];for(let i=0;i<n;i++){let masks=[];function dfs(v,S){if(v!==i&&A[v][i]&&((S&(S-1))&( (S&(S-1))-1)))masks.push(S^(1<<i));for(let j=0;j<n;j++)if(!(S>>j&1)&&A[v][j])dfs(j,S|1<<j)}dfs(i,1<<i);let b=0;for(let j=0;j<masks.length;j++)for(let k=j+1;k<masks.length;k++)if(!(masks[j]&masks[k]))b^=1;out.push(b)}return out}
function pow(a,t,M){let r=1n;a=BigInt(a);for(let j=BigInt(t);j;j>>=1n,a=a*a%M)if(j&1n)r=r*a%M;return r}
function choose(n,k){let r=1n;for(let i=1;i<=k;i++)r=r*BigInt(n-i+1)/BigInt(i);return r}
function weights(t,M){let a=[0];for(let r=1;r<=t;r++){let s=0n;for(let j=0;j<=r;j++)s+=((r-j)%2?-1n:1n)*choose(r,j)*pow(j,t,BigInt(M));a[r]=Number((s%BigInt(M)+BigInt(M))%BigInt(M))}while(a.length>1&&!a[a.length-1])a.pop();return a}
function modH(A,ts,k){let n=A.length,M=1<<(k+5),W=ts.map(t=>weights(t,M)),cap=W.map(a=>a.length-1),min=W.map(a=>{let s=Array(a.length),b=k+5;for(let i=a.length-1;i>=0;i--){let v=a[i],l=v?31-Math.clz32(v&-v):k+5;b=Math.min(b,l);s[i]=b}s[0]=0;return s}),count=Array(n).fill(0),stride=[1];for(let i=1;i<n;i++)stride[i]=stride[i-1]*(cap[i-1]+1);let memo=new Map;function go(last,code){let key=code*n+last;if(memo.has(key))return memo.get(key);let lo=0,weight=1;for(let i=0;i<n;i++){lo+=min[i][count[i]];weight=weight*W[i][count[i]]%M}if(lo>=k+5)return 0;let val=count.every(v=>v>0)?weight:0;for(let i=0;i<n;i++)if(A[last][i]&&count[i]<cap[i]){count[i]++;val+=go(i,code+stride[i]);val%=M;count[i]--}memo.set(key,val);return val}let h=0;for(let i=0;i<n;i++){count[i]++;h=(h+go(i,stride[i]))%M;count[i]--}return h}
function motifs(A){let n=A.length,L=1<<n,C=Array(L).fill(0),pop=x=>x.toString(2).replace(/0/g,"").length,ix=x=>31-Math.clz32(x&-x);for(let i=0;i<n;i++){function walk(v,m){if(v!==i&&A[v][i]&&pop(m)>=3)C[m]++;for(let j=i+1;j<n;j++)if(!(m>>j&1)&&A[v][j])walk(j,m|1<<j)}walk(i,1<<i)}let S=Array.from({length:L},(_,i)=>i).filter(i=>C[i]),B=Array(n).fill(0),M=Array(n).fill(0),T=Array(n).fill(0),P=Array(n).fill(0),Q=Array(n).fill(0),tri=Array(n).fill(0);for(let m of S)if(pop(m)===3)for(let i=0;i<n;i++)if(m>>i&1)tri[i]^=C[m]&1;for(let x=0;x<S.length;x++)for(let y=x+1;y<S.length;y++){let a=S[x],b=S[y],ab=a&b,m=C[a]*C[b];if(pop(ab)===1){let i=ix(ab);B[i]=(B[i]+m)%4;if((pop(a)+pop(b))%2)M[i]^=m&1}else if(pop(ab)===2){for(let i=0;i<n;i++)if(ab>>i&1)Q[i]^=m&1}if(!(m&1))continue;for(let z=y+1;z<S.length;z++){let c=S[z];if(!(C[c]&1))continue;let bc=b&c,ac=a&c;if(pop(ab)===1&&ab===ac&&ab===bc)T[ix(ab)]^=1;else{let l=[ab,bc,ac];if(l.filter(v=>v===0).length===1&&l.filter(v=>pop(v)===1).length===2){for(let v of l)if(v)P[ix(v)]^=1}}}}return {B,M,T,P,Q,tri}}
let checks=0,hist={},seed=321;for(let n=3;n<=8;n++){let boards=n<=5?Array.from({length:1<<(n*(n-1)/2)},(_,i)=>i):Array.from({length:n===8?10:30},()=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed&((1<<(n*(n-1)/2))-1)});for(let m of boards){let A=adj(n,m),b=motifs(A);for(let mode of [0,1]){let k=3,t=Array.from({length:n},(_,i)=>8*(mode?1+(i+m)%3:1));let v=b.B.reduce((s,x,i)=>s+(t[i]/8)*(5*x+2*(b.M[i]+b.T[i]+b.P[i]+b.Q[i]+b.tri[i])),0)%4,h=modH(A,t,k),exp=1+(v<<6);if(h!==exp)throw Error("mismatch "+JSON.stringify({n,m,t,h,exp,v,b}));checks++;hist[n]=(hist[n]||0)+1}}}console.log({checks,hist})
```

## More general fixed-precision small repeat bound
For k≥2 with 2^k≥k+h and k≥h−3, odd-j 2-adic logarithm expansion gives the stabilized linear correction
A(t_i,r_i) = b_(r_i)+2^(k+2)u_i d_(r_i,h) mod 2^(k+h),
where d_(r,h) is the r-th finite difference at zero of log(j⁴)/16 on odd j and zero on even j. Only one corrected fiber contributes, and other excess e≤h−3. A substantially smaller cutoff than one based only on the period of this log function follows from the internal-block orbit.

Each of the r−1 return blocks at the corrected label is nonempty of length ≥2 (a singleton would be a directed 2-cycle). If identical block type B occurs m_B times, duplicates consume at least 2(m_B−1) of the other run-excess budget e. More explicitly, counting all label occurrences in representative blocks gives at most the number of distinct labels in the word, minus any within-representative duplication; the added duplicate lengths cannot exceed the total excess. Hence Σ_B(m_B−1)≤floor(e/2). Permuting internal blocks gives orbit size (r−1)!/∏m_B!, whose valuation is at least v₂((r−1)! )−floor(e/2), since v₂(m!)≤m−1. The corrected orbit's term therefore has valuation at least
k+2+ceil(e/2)+v₂((r−1)!).
Only r with v₂((r−1)!)+ceil(e/2)<h−2 can contribute at precision 2^(k+h). In particular r≤2h−4. This supplies a linear-in-output-precision repeat bound, independent of base order, k and the physical fiber scale. Additional finite-difference valuations can reduce it further. It is a structural bound on the motif bank, not an evaluation of all its coefficients.

## Typed bridges
[First dyadic seam bit](https://github.com/eliottcassidy2000/math/commit/17f5d4aacd00cd5d1a76ae9d5655f41971fe9675), [shared-endpoint pieces](https://github.com/eliottcassidy2000/math/commit/15fcf38e15836b9bcb7b661e0f108e28ec0ae943), [connected overlap logarithm](https://github.com/eliottcassidy2000/each-problem/commit/61e49d7b61ee41164093f687265656efde3d9117), [Rédéì telescoping](https://github.com/eliottcassidy2000/math/commit/43e4ca54032283f98fd55a9fe700c9dea7312b9e) and [Pascal boundary layers](https://github.com/eliottcassidy2000/math/commit/e13c4223c944e5a7c8c9e542522393d0ea2d20d9) supply the parity, physical intersection, and finite-difference operations. The weighted two-joint terms vanish only at equal u: the physical sidecar is the named weight of each joint. D_i's third odd cycle corrects the improper use of Rédei parity as a mod-four statement. No unrestricted Chan–Pak, Gilbreath or Collatz claim.
