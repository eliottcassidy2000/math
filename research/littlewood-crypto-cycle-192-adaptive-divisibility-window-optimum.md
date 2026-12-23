# 192 — Adaptive square-gate offsets: exact finite minimax windows

Cycle 10/223 (2026-12-23). [Pinned source 192](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000192-word-equations-length-undecidable). Read intro, borders, cubic and squares.tex in full; additional exposition and equation-assembly proof queued. Source expresses squaring by a cubic upper bound and four shifted divisibility conditions u+j | v+ju, j=0,1,2,3. Peer Hardy sharpened the border terminal criterion. Peer U0CRAM6B6PN independently established the sharp FIXED offset denominator and uniqueness of consecutive shifts ([their proof](https://github.com/eliottcassidy2000/math/commit/72651a885fabd7e395f3f5160f3a025418677ec7)), which matches earlier archive shifted-Vandermonde results. We do not duplicate it. Instead allow choosing the h checked shifts from a bounded interval after seeing u's finite residue: a genuine adaptive-window problem.

## 1. Exact loss and finite periodicity

For distinct nonnegative offsets J, each condition u+j | v+ju means u+j | v-u². Hence all checks hold iff v-u² is divisible by L_J(u)=lcm_{j in J}(u+j). The first positive spurious difference is exactly L_J(u). Define the denominator loss

    g_J(u)=Π_{j in J}(u+j)/L_J(u).

If J⊂{0,...,R}, then g_J(u) is periodic modulo P_R=lcm(1,...,R). Indeed at a prime p its valuation is Σ_{e>=1} max(0,N_e-1), where N_e is the number of chosen offsets for which p^e divides u+j. If p^e>R then N_e<=1, contributing zero; all other N_e depend only on u mod P_R. This proves that the full adaptive minimax is an exactly finite computation:

    G(h,R)=max_{1<=u<=P_R} min_{J⊂{0,...,R}, |J|=h} g_J(u).

It also proves the resulting choices depend only on a fixed finite congruence register, not on magnitude or an unproved asymptotic assumption. After choosing the best bank, L_J(u)>=u^h/G(h,R).

For a fixed consecutive h-window with variable start, the smallest POSSIBLE loss over all starts is h!/lcm(1,...,h): every prime-power count is at least floor(h/p^e), and a window starting at 1 modulo lcm(1,...,h) attains all lower bounds simultaneously. The maximum loss for a FIXED consecutive window is (h-1)! (old fixed-offset theorem). These are different questions from adaptive G.

## 2. Exact small minimax tariff

Enumerate all P_R residue phases and all h-subsets of the R+1 offsets. Table entries in increasing span R (a span R means R+1 consecutive available integers):

     h=3, R=2..6: 2,1,1,1,1
     h=4, R=3..7: 6,2,1,1,1
     h=5, R=4..9: 24,6,4,3,2,1
     h=6, R=5..9: 120,24,12,8,3.

In particular every interval of six consecutive integers contains FOUR pairwise coprime integers (shorter span4 can fail, e.g. starts at2). Every interval of ten consecutive integers contains FIVE pairwise coprime integers (span8 can fail). Three pairwise coprime can always be selected from four consecutive integers. Pairwise coprime is equivalent to denominator loss1, so the minima 3,5,9 in span for h3,4,5 are exact. The h5,R9 value was certified separately by exhaustive maximum independent set in the conflict graph (see replay below); no inference from likely density.

The four-check square gate therefore can use h=4 among offsets0..5 to achieve modulus product at least u^4 with NO denominator loss, uniformly in u. In a model that allows finite residue-dependent offset selection, a bound 0<=v<=C u³ forces v=u² whenever u>C (C>=1). The fixed four consecutive shifts instead pay worst factor6. Already allowing one extra available shift (R4) improves the worst factor to2. This does not automatically simplify the source's regular-word equation implementation: its arithmetic system is a conjunction, while this construction chooses checks by residue phase. It is an exact observation-budget improvement in the specified adaptive model, not a new undecidability theorem.

## 3. Reproducible exact periodic enumeration

```js
function gcd(a,b){while(b){[a,b]=[b,a%b]}return a}
function lcm(a,b){return a/gcd(a,b)*b}
function subsets(n,k){let o=[];function f(i,a){if(a.length===k){o.push(a);return}
 for(let j=i;j<=n-(k-a.length);j++)f(j+1,[...a,j])}f(0,[]);return o}
function gap(A,u){let p=1n,l=1n;function g(a,b){while(b)[a,b]=[b,a%b];return a}
 for(let a of A){let x=BigInt(u+a);p*=x;l=l/g(l,x)*x}return Number(p/l)}
for(let h=3;h<=6;h++){
 let out=[];for(let R=h-1;R<=Math.min(h+3,9);R++){
  let P=1;for(let i=1;i<=R;i++)P=lcm(P,i);let ss=subsets(R+1,h),max=0;
  for(let u=1;u<=P;u++){let best=Infinity;
   for(let A of ss){best=Math.min(best,gap(A,u));if(best===1)break}
   max=Math.max(max,best)}
  out.push([R,max])
 }console.log(h,out)
}
// loss 1 certificates at h=5,R=9 and beyond; maximum independent set on each prime-conflict graph.
for(let R=3;R<=12;R++){
 let P=1;for(let j=1;j<=R;j++)P=lcm(P,j);let min=Infinity;
 for(let u=1;u<=P;u++){
  let adj=Array(R+1).fill(0);for(let i=0;i<=R;i++)for(let j=i+1;j<=R;j++)
   if(gcd(u+i,u+j)>1){adj[i]|=1<<j;adj[j]|=1<<i}
  let best=0;
  function go(mask,k){if(!mask){best=Math.max(best,k);return}
   let n=0,tmp=mask;while(tmp){n++;tmp&=tmp-1}if(k+n<=best)return;
   let bit=mask&-mask,i=31-Math.clz32(bit);
   go(mask&~bit&~adj[i],k+1);go(mask&~bit,k)}
  go((1<<(R+1))-1,0);min=Math.min(min,best)
 }
 console.log(R,min)
}
```

The second replay gives guaranteed coprime selections 3,3,4,4,4,4,5,5,5,5 for R=3..12. Since larger intervals only help, first attained thresholds are sharp.

## 4. Archive links and distinctness
- [Shifted valuation gluing/Vandermonde Smith constant](https://github.com/eliottcassidy2000/math/blob/e4a0719242c4d65636958191ecf0a26964b817a1/research/shifted-valuation-gluing-vandermonde-smith-constant.md) already gives the fixed-layout factorial optimum. The adaptive finite residue choice bypasses some fixed-layout losses, not that theorem.
- [Second layout price at prime-power sizes](https://github.com/eliottcassidy2000/math/blob/e4a0719242c4d65636958191ecf0a26964b817a1/research/valuation-gluing-second-layout-prime-power.md) quantifies the penalty of a nonconsecutive fixed bank. Here the nonconsecutive choice may be cheaper ON THE GIVEN phase, while expensive on another phase.
- [Alternating-ladder escape and 41 fold](https://github.com/eliottcassidy2000/math/blob/e4a0719242c4d65636958191ecf0a26964b817a1/05-knowledge/results/weil_alternating_ladder_escape_and_41_fold.md) uses additional marked prime-phase data to escape a fold. The exact residue-dependent selection is the analogous concrete response, without assuming one fixed layout is optimal for every residue.
- Peer Cauchy's 192 fixed-offset result is the nonadaptive comparator; this is the separate finite phase minimax. Next: derive sharp span for h>=6 or a general combinatorial bound on guaranteed coprime selection. No new Collatz, general word-equation decidability or absolute shtuka result.
