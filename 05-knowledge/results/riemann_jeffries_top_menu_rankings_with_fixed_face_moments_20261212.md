# All top-menu dice rankings can vary while a finite moment bank stays fixed

December 12, 2026. Fix n≥r≥2 and K≥1. There is a **single finite collection of distinct positive integer face labels**, a common face count F, and a common vector of the first K raw face moments, such that every assignment of weak rankings to the r-player menus is attained by distributing those labels among the n fair dice. The moment vector is identical across players **and across schedules**. Every smaller menu remains exactly tied. For fixed r,K, both F and the largest label can be bounded polynomially in n.

This is a one-roll simultaneous hypertournament result, obtained from [Cinna Davis and GPT-6.2 Astra's corrected construction for Jeffries](https://github.com/1337isnot1337/solved-conjectures/blob/830dca49cbc4ed0c1908702b8ac194e28962661e/results/jeffries-hypertournaments/proof.md), with [Jeffries's original statement](https://hdl.handle.net/20.500.12876/Ewpa01Ov) in §6.4. It is complementary to [Nemenyi's moment invisibility for unequal-roll sample means](https://github.com/eliottcassidy2000/math/commit/69ba4f6364ac7d8e21d0d2863513cdad5fd67022) and [Sylvester's sharp shared-alphabet pairwise label count](https://github.com/eliottcassidy2000/math/commit/8d81799246370904bd142ff601e120a86b8b1070). Here labels are all distinct, and rankings in groups with more than two members can be programmed independently.

## A moment-neutral pair of switch banks

Use the corrected construction in one finite block of layers. Fix a marked pair i,j in a top menu S. Let B0 be an equal-win baseline, and B1 the same block after an isolated unit transfer from j to i in S. Their union of numeric labels is the same. The baseline remains balanced if the whole block is translated in the order of the layers. And the difference is still an isolated unit transfer when its layer indices shift by H: in a menu through size r, expanding each smaller-face count as old count plus H writes the change as a sum of changes in submenus. Only the top menu S can contribute. Any common strictly increasing relabeling of a block preserves these score facts provided its labels remain in the same relative order.

Put L=2^(K+1)−1. For l in 1,…,L set ε_l=(-1)^(1+popcount(l)). The signed even-power identity is not needed: full Prouhet cancellation gives
```
Σ_l ε_l = 1,      Σ_l ε_l l^p = 0 for 1≤p≤K.
```
For a proof, include index zero with opposite sign, expand l^p in its K+1 binary digits, and cancel on a digit omitted by each monomial.

Place a copy of the block at labels l(z+a), with z chosen large enough that these homothetic copies are in disjoint ordered intervals. The value a is the original label. In the default bank, copy l uses B1 if ε_l is negative and B0 otherwise. In its switched bank reverse that selection. On any die the change in p-th power sum is its fixed difference between translated B1 and B0, multiplied by Σ ε_l l^p. It is exactly zero for p≤K; face counts are unchanged too. But the win-count difference is still a unit transfer because each copy contributes ε_l in S alone.

Now append a second, identical default bank with i and j relabeled throughout. Its default transfers cancel those of the first bank, leaving an exactly tied *module*. Switching the first bank gives +1 and switching the second gives −1, without changing the module's raw moments on any die. All blocks still use their same label sets. Translating either entire bank preserves the moment cancellation by the binomial theorem.

Concatenate one such module for each unordered pair in each r-menu. Switch the appropriate bank for each strictly ranked pair, and neither bank for a tied pair. The exact total changes for a player in a menu count the players strictly below minus those strictly above, yielding all requested weak rankings. Smaller menus never change. The collective moment vector at this stage is schedule-independent, but may still depend on the player.

## Equalize the players without losing the switches

Take N=n^(K+1) homothetic copies of the whole module collection, with scale e+1 for e=0,…,N−1 and another large common pretranslation to separate their label intervals. In copy e, cyclically relabel the dice by the sum of the K+1 base-n digits of e, modulo n. In each class of this digit sum, the total of (e+1)^p is the same for p≤K: expand in the K+1 digits and vary one omitted by a monomial. Each die now gets the same weighted sum of the original players' moment vectors. The moments stay equal when programming switches in the copy e=0 alone. Other copies remain tied and use their unchanged baseline assignments.

For fixed r,K, the corrected construction starts with O_r(n^r) faces in a one-unit block. There are O_r(n^r) modules; each uses only a K-dependent number of copies, then the final Prouhet bank multiplies face count by n^(K+1). This gives the coarse bound F=O_(r,K)(n^(2r+K+1)). The first ordered concatenation can use labels up to O_(r,K)(n^(2r+1)); separating the last N homothetic scales costs at most another factor O(N²), hence labels O_(r,K)(n^(2r+2K+3)). Sharpness of either bound is not asserted.

## Shared orientation banks improve the face bound

The small modules make the replay transparent. Instead prewire every possible site in one baseline per transfer direction. This improves the face bound to O_(r,K)(n^(r+K+1)) and the label bound to O_(r,K)(n^(r+2K+3)).

For each top menu and pair, use a fixed local stencil with distinct offsets. For all r, such a stencil follows by taking distinct x_U, then applying the corrected proof's signed dilations at offsets l(1+M x_U), 1≤l<M=2^(r−1). One arithmetic progression per offset, with stride larger than the offset span, reserves a distinct site for each menu's field-polynomial address and pair-slot interval. The selected tie-order index is fixed. In each Prouhet replica, use the source's freedom to assign slot names so that the initial adjacent orientation encodes the stencil sign times the direction of its bank times ε_l. The entire unswitched baseline is still tied: each assignment is fixed across all tie-order indices of that fiber.

Now activate the whole switch family for each chosen pair in its designated direction bank, or neither bank for a tie. Corresponding switches use exactly the same adjacent label positions in every replica, with owner order reversed according to ε_l. Thus each site's moment difference is the same signed multiple ε_l l^p of one fixed difference and cancels exactly. The top-menu transfer still adds to one by the translation property and Σ ε_l=1. Every menu uses the same two shared banks, with just O_(r,K)(n^r) faces before the outer cyclic equalizer. The preceding argument then gives the improved bounds.

## Why gaps between labels matter

For comparison, in the [consecutive-label fixed-outsider local model](https://github.com/eliottcassidy2000/math/commit/56ad488b1cc4cd7360b2a7a2d5046366f7b4238c), an isolated top r-menu transfer automatically preserves raw moments through r−2, but changes the receiving die's (r−1)-st raw power sum by **exactly (r−1)!**. Let m=r−2. The lower of the two adjacent labels in layer h is nh+|U|+1, where U is the subset of the other marked players that precedes the pair. The p-th power difference of the two adjacent labels is a polynomial in h and the indicator variables for U of total degree at most p−1. The transfer's moment-cube equations annihilate all such monomials of degree below m. At p=m+1 the lone surviving monomial is the product of all m indicators, with coefficient (m+1)m!; terms involving h are annihilated. This obstruction holds where the full filtered moment equations apply (for example with at least m outsider players). The homothetic gaps deliberately escape this consecutive-label restriction without changing layer orders.

## Three archive draws

- [Pollock gap addresses](https://github.com/eliottcassidy2000/math/commit/8985cec7be0efffde86d0b8da682a1c497acf14d): equal moments can be kept while a marked gap still changes. Here the marked gap is encoded as a win in one group.
- [Carry-free Sidon blocks](https://github.com/eliottcassidy2000/math/commit/8ecae3e73f76cb290e8a97e8781f58559309c9f6): use separating addresses to preserve independently chosen operations. The large pretranslations keep the homothetic copies in distinct layer intervals.
- [Signed Lonely Runner character-chain layers](https://github.com/eliottcassidy2000/math/commit/24781e13b770f1e5882eb218e0c39d54f36b9710): retaining the signed cancellation separately from its magnitude matters. Here the unweighted sign sum is one but the moment-weighted sign sums vanish.

## Replay

A literal three-player example programs both opposite triple preferences and a tie; all pair scores tie and the first K moments coincide exactly across dice and schedules for K=1,2,3. The nine scheduled cases use the exact layered tuple-count formula and integer power sums.

```js
const A=[[2,0,1],[1,0,2],[1,0,2],[0,1,2],[1,2,0],[2,0,1],[2,0,1],[0,2,1],[2,1,0],[2,1,0],[0,1,2],[1,0,2]],D=[[2,1,0],[0,1,2],[0,1,2],[1,0,2],[1,2,0],[2,0,1],[2,0,1],[0,2,1],[2,1,0],[2,1,0],[0,1,2],[1,0,2]];
const bitcount=n=>{let k=0;while(n){n&=n-1;k++;}return k;};
const labels=p=>p.map((r,h)=>r.map((v,j)=>[BigInt(3*h+j+1),v]));
const L0=labels(A),L1=labels(D);
const last=B=>B.at(-1).at(-1)[0];
const move=(B,c,k=1n,perm=x=>x)=>B.map(A=>A.map(([v,i])=>[c+k*v,perm(i)]));
const relabel=(B,shift)=>move(B,0n,1n,i=>(i+shift)%3);
const cat=(A,B)=>A.concat(move(B,A.length?last(A):0n));
function group(K,toggle,mirror){
 const L=(1<<(K+1))-1,z=BigInt(L+1)*last(L0);let out=[];
 for(let l=1;l<=L;l++){
  const positive=bitcount(l)%2===1;
  const use=toggle?positive:!positive;
  const B=move(use?L1:L0,z);
  out.push(...move(B,0n,BigInt(l),x=>mirror&&x<2?1-x:x));
 }
 return out;
}
function locked(K,schedule){
 return cat(group(K,schedule===1,false),group(K,schedule===-1,true));
}
function digitSum(e){let s=0;while(e){s+=e%3;e=Math.floor(e/3);}return s%3;}
function assemble(K,schedule){
 const count=3**(K+1),baseline=locked(K,0),z=BigInt(count+1)*last(baseline);let all=[];
 for(let e=0;e<count;e++){
  const B=relabel(e===0?locked(K,schedule):baseline,digitSum(e));
  all.push(...move(move(B,z),0n,BigInt(e+1)));
 }
 return all;
}
function verify(B,K,schedule){
 const M=Array.from({length:3},()=>Array(K).fill(0n)),
       S=Array.from({length:8},()=>[0n,0n,0n]);
 let last=0n;
 B.forEach((layer,h)=>{
  const place=[];
  layer.forEach(([l,i],j)=>{if(l<=last)throw Error("order");last=l;place[i]=j;
   let e=1n;for(let p=0;p<K;p++){e*=l;M[i][p]+=e;}
  });
  for(const mask of [3,5,6,7])for(let i=0;i<3;i++)if(mask>>i&1){
   let f=1n;for(let j=0;j<3;j++)if(j!==i&&(mask>>j&1))f*=BigInt(h+Number(place[j]<place[i]));
   S[mask][i]+=f;
  }
 });
 for(const mask of [3,5,6,7]){
  const k=bitcount(mask),t=BigInt(B.length)**BigInt(k)/BigInt(k);
  for(let i=0;i<3;i++)if(mask>>i&1){
   const e=mask===7?BigInt(schedule*([1,-1,0][i])):0n;
   if(S[mask][i]!==t+e)throw Error("winner count");
  }
 }
 if(M.some(r=>r.some((z,i)=>z!==M[0][i])))throw Error("cross-player moments");
 return {signature:M[0].map(String).join(","),F:B.length};
}
for(let K=1;K<=3;K++){
 const V=[-1,0,1].map(s=>verify(assemble(K,s),K,s));
 if(new Set(V.map(x=>x.signature)).size!==1)throw Error("cross-schedule moments");
 console.log({K,faces:V[0].F,schedules:3});
}
```
