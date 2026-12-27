# Exact ternary-hidden uniform Collatz census at substitution lengths 2, 3, 4

Applying the [successor-forest theorem](https://github.com/eliottcassidy2000/math/commit/334ff85dc009b03390c0dac39a55706af519eb57) to fixed points of primitive 3-symbol q-uniform substitutions, with arbitrary nonconstant binary coding, gives:

- q=2 and q=3: no possible non-eventually-periodic positive integer Collatz realization, including finite suffixes.
- q=4: the complete normalized candidate bank reduces to THREE rules with one eligible coding each:
```
sigma(0) sigma(1) sigma(2)   stationary weights      letter coded zero
0121     0221     1222        (1,3,7)                0
0122     0002     2220        (4,1,9)                1
0122     0021     2022        (3,1,7)                1
```
Other symbols are coded one. These three are NOT asserted to be realizable. Their direct initial parity bits are respectively 01,10,10, so none can be the parity word of a least nonconvergent positive integer: that integer must be odd, and 10 gives a strict descent after two shortcuts for x>1. This last statement concerns the direct fixed-point coding, not arbitrary suffixes of it. The possible realization of suffixes or arbitrary nonleast orbits remains open at q=4.

## 1. Exact normalization, density and context inequalities

Rename the prolongation letter 0. If its image begins 00 then the two adjacent blocks repeat, forcing gamma>=1, impossible since gamma<=log2(3/2). Rename the next letter 1, so sigma(0) begins 01. Enumerate all remaining images as ternary words of length q, with no restriction on the binary code yet.

If the row-count transition matrix is M=(a,b,c;d,e,f;g,h,i), stationary weights are proportional to
    (dg+dh+fg, bh+bg+ch, cf+cd+bf).
This is the elementary directed spanning-tree formula, or direct solution of wM=qw. All three positive iff the chain is irreducible. The loop at 0 from the normalization implies aperiodicity, hence primitivity. The most favorable possible coding marks a minimum-weight symbol zero and the others one. Write A=sum(w)-min(w), B=sum(w), the largest possible binary odd density A/B. Any smaller coding density gives smaller gamma and cannot rescue a failed inequality. The hidden K=3 forest bound requires gamma>=2/5, equivalently
    3^(5A) >= 2^(7B).
Use literal integer powers to filter it.

For any r,s let J be the largest integer with
    3^(JA) < 2^((J+r+s)B).
This is exactly J gamma<r+s at the favorable density. Test actual hidden input contexts and their successor contexts in the first J+1 starts, using union-find to detect loops or parallel-edge cycles in the projected graph. The ordinary single-context repetition test with J chosen by r alone detects equal hidden factors earlier than the allowed height threshold. Exact integer comparisons at the boundaries make the proof independent of numerical logarithm tolerance; the floating estimate merely initializes a search which is adjusted in both directions.

## 2. Complete replay through q=4

For q=2,3,4 the exact enumeration at r,s<=64 gives:
- q=2: primitive 31, favorable-density survivors 0, initial forest tests (1,1),(1,2),(1,4) survive 0, then repeated factors survive 0, all two-context forest tests survive 0.
- q=3: primitive 1517, favorable-density survivors 90, initial forest tests (1,1),(1,2),(1,4) survive 0, then repeated factors survive 0, all two-context forest tests survive 0.
- q=4: primitive 50775, favorable-density survivors 4930, initial forest tests (1,1),(1,2),(1,4) survive 158, then repeated factors survive 18, all two-context forest tests survive 4.
Thus q2 and q3 are closed already at the initial tests, agreeing with the direct density bank. The four q4 survivors of the larger finite forest bank are
- (0121, 0221, 1222), weights (1,3,7), A/B=10/11.
- (0121, 0222, 1222), weights (1,3,10), A/B=13/14.
- (0122, 0002, 2220), weights (4,1,9), A/B=13/14.
- (0122, 0021, 2022), weights (3,1,7), A/B=10/11.
The previously surviving fifth rule (0121,1022,2122), weights (1,3,7), is eliminated by the explicit matching hidden factors at starts 158 and 222 of length 98 in sigma^infty(0) (both ends indexed from zero). The inequality is 3^2220 < 2^3520, precisely 222 gamma < 98 for density 10/11. The exact rule extends enough after four or five iterations; verifying substring equality needs only 320 characters.

The remaining rule (0121,0222,1222), weights (1,3,10), has the unique density-eligible code 0→0 and 1,2→1. Its depth-k coded block partition alternates EXACTLY:
    even k: {0}|{1,2}
    odd k:  {0,1}|{2}.
To verify, replace symbols in the three images by their current equivalence class and compare all three resulting 4-letter words. The two partitions map to one another, with the stated even partition at depth zero. Thus its coded depth bank always contains just two distinct words. The quotient-depth form of the successor-forest obstruction applies on either recurrent subsequence and excludes it, irrespective of the three hidden states. This is the extra ingredient beyond a census of the original hidden factor graph.

For each of the final three rules every coding other than the indicated unique minimum-weight zero has density too low for gamma>=2/5. No conclusion of general q4 exclusion is claimed; the three remaining rules pass these necessary tests.

## 3. Executable exact integer replay

```js
function exactTernary(q,R){
 const all=Array.from({length:3**q},(_,x)=>Array.from({length:q},(_,i)=>Math.floor(x/3**(q-1-i))%3).join('')),first=all.filter(s=>s.startsWith('01'));
 function weights(w){let [[a,b,c],[d,e,f],[g,h,i]]=w.map(s=>[0,1,2].map(i=>[...s].filter(x=>+x===i).length));return [d*g+d*h+f*g,b*h+b*g+c*h,c*f+c*d+b*f]}
 function grow(w,n){let s='0';while(s.length<n){let t='';for(let x of s){t+=w[+x];if(t.length>=n)break}s=t}return s.slice(0,n)}
 let cache=new Map;function maxJ(A,B,k){let key=A+','+B+','+k;if(cache.has(key))return cache.get(key);let j=Math.floor(k/(A/B*Math.log2(3)-1));while(j>=0&&3n**BigInt(j*A)>=2n**BigInt((j+k)*B))j--;while(3n**BigInt((j+1)*A)<2n**BigInt((j+1+k)*B))j++;cache.set(key,j);return j}
 function forest(s,r,l,J){let p=new Map(),v=new Map(),uf=[];function id(x){if(!v.has(x)){v.set(x,uf.length);uf.push(uf.length)}return v.get(x)}function rt(x){while(uf[x]!==x)x=uf[x];return x}for(let j=0;j<=J;j++){let x=s.slice(j,j+r),y=id(s.slice(j+r,j+r+l));if(p.has(x)){let a=rt(p.get(x)),b=rt(y);if(a===b)return false;uf[a]=b}p.set(x,y)}return true}
 function rep(s,A,B){for(let r=1;r<=R;r++){let J=maxJ(A,B,r),seen=new Set;for(let j=0;j<=J;j++){let x=s.slice(j,j+r);if(seen.has(x))return false;seen.add(x)}}return true}
 let prim=0,dense=0,early=0,afterrep=0,surv=[];
 for(let a of first)for(let b of all)for(let c of all){let w=[a,b,c],ws=weights(w);if(ws.some(x=>!x))continue;prim++;let B=ws.reduce((a,b)=>a+b,0),A=B-Math.min(...ws);if(3n**BigInt(5*A)<2n**BigInt(7*B))continue;dense++;let s=grow(w,maxJ(A,B,2*R)+2*R+1),ok=true;for(let l of [1,2,4])if(!forest(s,1,l,maxJ(A,B,1+l))){ok=false;break}if(!ok)continue;early++;if(!rep(s,A,B))continue;afterrep++;for(let r=1;r<=R&&ok;r++)for(let l=1;l<=R;l++)if(!forest(s,r,l,maxJ(A,B,r+l))){ok=false;break}if(ok)surv.push({w,ws,A,B})}
 return {q,R,prim,dense,early,afterrep,surv}
}
for(let q=2;q<=4;q++) console.log(exactTernary(q,64));
```
The explicit length-98 witness can be verified by expanding 0 until length>=320, checking s.slice(158,256)===s.slice(222,320) and 3n**2220n<2n**3520n. The alternating partition takes two 3-row comparisons and inducts. All finite comparisons are exact; the resulting exclusion is for every actual integer seed and every substitution depth in those families, not a bounded trajectory scan.

## Archive connections and next test
- [Height-factor repetition](https://github.com/eliottcassidy2000/math/blob/9cef0529b2e80e13b6c82c100a6d0f3d687dea1d/research/hadamard-collatz-height-factor-repetition-morphic-parity-obstructions.md) supplied finite binary primitive length cutoff; this census uses the stronger exact 2/3 carry forest and a coded partition invisible to the hidden-letter count.
- [Successor forest and one varying column](https://github.com/eliottcassidy2000/math/commit/334ff85dc009b03390c0dac39a55706af519eb57) allows a large hidden alphabet but repeatedly binary projected word bank. The eliminated alternating-partition rule is another concrete use of that criterion, even though it is not a one-column substitution.
- [Five-block finite height gate](https://github.com/eliottcassidy2000/each-problem/commit/986ea624a46b8fdb478402275c3fc0b6ed8a329b) keeps exact actual positive integer states, not arbitrary 2-adic addresses.

A next test on the three genuinely three-block survivors is a stronger actual carry condition beyond the forest and fixed-length hidden recurrence. Direct ordinary-integer existence is NOT established by surviving the finite rule bank. No unrestricted Collatz proof.