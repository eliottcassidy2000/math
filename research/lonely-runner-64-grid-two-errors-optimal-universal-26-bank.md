# The 64-grid two-error universal physical optimum is 26

In the [64-grid phase observation problem](https://github.com/eliottcassidy2000/math/blob/99474162d466e9ce3c970bef4ad0caba6e011231/research/lonely-runner-64-grid-two-error-universal-physical-reads.md), **26 fixed physical reads** recover the full sixteen-coordinate phase state from two wrong counts over the integers and every modulus. This is optimal in the all-moduli problem. The entire change to [the 26-bank with a ternary defect](https://github.com/eliottcassidy2000/math/blob/ff9b3bd1842162ac0cc2afc1dc92c171a35bb866/research/lonely-runner-64-grid-two-errors-26-integers-except-ternary.md) is to replace the singleton guard **[25] by the pair [11,19]**. The guards in each read are actual odd-part labels; the reads are distinct and none uses more than three guards.

## Why this replacement is targeted, not just another random bank

In the old systematic coordinates the new pair is
```
(0,0,−1,0,−1,2,0,−2,2,0,0,1,0,0,1,−1).
```
Its coordinate at zero-based index 4 is −1, so replacing old basis row 4 keeps an integral basis. Its values at coordinates 6 and 7 differ by 2, hence it detects the old ternary difference e6−e7. The removed read is outside the old ternary disagreement set {6,7,17,23}, so the witness's support grows to five rather than merely moving.

To prune possible swaps, hold the old coordinates fixed and enumerate the physical intersections of the sixteen sign-folded guard rows. There are 354 distinct raw masks including the empty conjunction. For each candidate replacement, every binary weight-five word that uses the removed read must see a nonzero answer at the new read; otherwise distance drops to four. Also retain the old ternary disagreement directions until that repair is checked. These two screens leave only the stated swap among distinct, previously unused raw masks. The complete integer minor check below, not either screen, certifies that no new defect appears.

## All-moduli certificate

Transform using the new physical basis to obtain [I; E]. Delete four rows. If k identity rows go missing, eliminate the other identity coordinates and retain the corresponding k columns on surviving extra rows. The gcd of their maximal minors is 1 for every one of the 14,740 nontrivial deletions. The other 210 deletion patterns leave the whole identity block intact. Thus each deletion leaves a primitive integer embedding (an integer left inverse). Over any modulus the surviving rows remain injective. Two possible states each consistent outside two erroneous replies would agree off at most four rows, so they coincide.

For optimality, reduction mod 2 requires a binary linear [n,16,≥5] code. The [lower bound in the earlier physical-read proof](https://github.com/eliottcassidy2000/math/blob/99474162d466e9ce3c970bef4ad0caba6e011231/research/lonely-runner-64-grid-two-error-universal-physical-reads.md#the-26-read-lower-bound) excludes n≤25 using shortening, parity extension and Simonis's theorem. This does not assert that integer-only recovery has the same lower bound without the universal requirement.

```js
const L=[[17,21,23],[17,21,31],[7,13,15],[3,17,21],[15,23,27],[7,9],[7,13,23],[21,27,31],[17,25,31],[5,21,25]];
const B=[[],[1,3,5],[5],[1,5],[11,19],[1,25],[61],[1,61],[3,5],[1,49],[53],[1,53],[9],[1,9],[45],[1,45]];
const row=g=>Array.from({length:16},(_,i)=>Number(g.every(u=>{const r=u*(2*i+1)%64;return r>16&&r<48;})));
const Q=B.map((b,i)=>[...row(b),...Array.from({length:16},(_,j)=>+(j===i))]);
for(let k=0;k<16;k++){
 let i=k;while(Math.abs(Q[i][k])!==1&&i<15)i++;if(Math.abs(Q[i][k])!==1)throw Error("pivot");
 [Q[k],Q[i]]=[Q[i],Q[k]];if(Q[k][k]<0)Q[k]=Q[k].map(x=>-x);
 for(let r=0;r<16;r++)if(r!==k&&Q[r][k]){const a=Q[r][k];Q[r]=Q[r].map((x,j)=>x-a*Q[k][j]);}
}
function phys(g){const r=row(g);return Array.from({length:16},(_,j)=>r.reduce((s,x,i)=>s+x*Q[i][16+j],0));}
function subsets(n,k,i=0){if(k===0)return [[]];return Array.from({length:Math.max(0,n-i-k+1)},(_,j)=>j+i).flatMap(v=>subsets(n,k-1,v+1).map(a=>[v,...a]));}
function det(a){if(!a.length)return 1;return a[0].reduce((s,x,j)=>s+(j%2?-1:1)*x*det(a.slice(1).map(r=>r.filter((_,i)=>i!==j))),0);}
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
function check(extra,cap=Infinity) {
 const E=extra.map(phys),n=E.length;let fails=[],tests=0;
 for(let k=1;k<=4;k++){
  const S=subsets(n,k),U=subsets(n,4-k);
  for(const I of subsets(16,k)){
   const Z=S.map(J=>det(J.map(j=>I.map(i=>E[j][i]))));
   for(const drop of U){
    let g=0;
    for(let j=0;j<S.length&&g!==1;j++)if(Z[j]&&S[j].every(a=>!drop.includes(a)))g=gcd(g,Z[j]);
    tests++;if(g!==1){fails.push({I,drop,g});if(fails.length>=cap)return {tests,fails};}
   }
  }
 }return {tests,fails};
}


if(new Set([...B,...L].map(g=>row(g).join(""))).size!==26)throw Error("repeated physical row");
const max=Math.max(...L.flatMap(g=>phys(g).map(Math.abs)));
if(24*max**4>=Number.MAX_SAFE_INTEGER)throw Error("integer determinant range");
const {tests,fails}=check(L);
if(tests!==14740||fails.length)throw Error(JSON.stringify({tests,fails}));
```

Archive links: the [marked physical seam budget](https://github.com/eliottcassidy2000/math/blob/da643a396318deaea597eb49903fad74d5ea1767/research/lonely-runner-four-coset-adaptive-physical-seam-with-one-error.md) distinguishes admissible physical queries from unrestricted encodings; [named Golay-style cut readouts](https://github.com/eliottcassidy2000/math/commit/862b839e60b1846e3aae058d7b78e77d95feae4d) suggest screening by actual disagreement supports; the [local Smith atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/2026-12-12-shannon-marked-reads-and-common-witnesses.md) requires integral tests even after a binary-distance check. This settles the finite all-moduli observation problem, not the general Lonely Runner conjecture.
