# A coarse quotient and one parity bit give the exact first Gilbreath seam

This answers a local question raised by the [growing actual-prime ribs](https://github.com/eliottcassidy2000/math/blob/31c59ed25a856f91df5d54f5410f571f0104bf69/research/gilbreath_growing_hot_ribs_prime_barrier_20261214.md): when two ribs stay tall by a congruence mark, what information do we still need at their first meeting? Their unsigned residue classes do **not** decide cancellation, even on actual consecutive primes. An exact coarse-quotient read plus an orientation parity does.

Let the half-gap word be (L,g₁,…,g_d,R), with all gᵢ multiples of m and with both exterior gaps nonzero modulo m. This includes a maximal run of primes in class a modulo 2m, as long as the two outside primes are not in a. Write each exterior gap x=mj+r with 0<r<m. Until the first seam, each rib evolves by folding against a multiple m h of m: the h values on each side are just the endpoint reads of the successive iterates of the divided interior word (g₁/m,…,g_d/m). No assumption compares a rib height with its sibling height.

## Exact quotient and orientation

On the open unit interval in scaled coordinates between j and j+1, the fold x↦|x−mh| has no breakpoint. It gives the exact integer update

    j' = j − h         when j ≥ h;
    j' = h − j − 1     when j < h.

In the first case the residue r stays put; in the second it becomes m−r. Thus the quotient path does not depend on r. More strongly the orientation after any number t of steps can be recovered without storing which steps flipped:

    flip parity = j₀ + j_t + Σ_(steps) h  mod 2.

Indeed j+j'+h is even in the first case and odd in the second. Sum this relation and the interior quotients cancel modulo two. Denote the terminal quotients J_L,J_R and oriented terminal remainders ρ_L,ρ_R. The first common seam is exactly

    |m(J_L−J_R)+ρ_L−ρ_R|.

For an integer threshold B<m, a seam of height ≤B is possible only when the quotient difference is 0 or ±1. If it is zero, the exact test is |ρ_L−ρ_R|≤B. If J_L=J_R+1 then it is ρ_R−ρ_L≥m−B; the other adjacent case reverses the roles. In particular **a zero seam requires equal quotients and equal oriented remainders**.

There is an arithmetic elimination test before doing any quotient arithmetic. If the original prime run has outside prime residues b,c modulo 2m, the seam is congruent, up to sign, to one of (c−b)/2 and (2a−b−c)/2 modulo m. These are integers using odd representatives; changing representatives only adds multiples of m. If both have circular distance greater than B from zero modulo m, the seam exceeds B regardless of folds. If exactly one is close, the orientation parity decides whether it is the admissible branch, but the quotient test is still required. Neither this test nor the prime-rib supply theorem prescribes both exterior prime residues.

## A sharp loss-of-information example in actual primes

Here are two consecutive-prime packets with the **same full mod-6 residue sequence** (1,5,5,5,1), the **same interior half-gap word** (3,3), and the **same final quotient pair** (0,0) for m=3:

- (43,47,53,59,61) has half-gaps (2,3,3,1), final ribs (1,2), and seam 1.
- (547,557,563,569,571) has half-gaps (5,3,3,1), final ribs (2,2), and seam 0.

In both packets the initial residues of the flanks are (2,1). The left initial quotient changes by one across packets, so that one parity bit distinguishes the seams. Thus even keeping the full residue word, interior branch, and final quotients does not recover the first seam without the orientation read. A zero here is an interior cell, not a counterexample to the wall at prime 2.

The [near-cap excision theorem](https://github.com/eliottcassidy2000/math/blob/65b44eb8db9eb925ac12493a3b52c62600eb57fe/research/gilbreath_prime_run_near_cap_excision_20261214.md) is complementary: it excludes the seam from a specified budgeted spine on a modular run even if the seam value itself is not read. The present result reads the actual value (or tests a particular threshold) when that hypothesis is unavailable. Neither forces a wall spine to contact a rib.

## Archive mechanisms

- [June parity/carry bridge](https://github.com/eliottcassidy2000/math/blob/22c580d70f20a35514cd120b183f17fd00bc8d16/05-knowledge/hypotheses/HYP-2230-lrc14-parity-carry-bridge.md) separates a coarse residue from the parity of its lift. Here the low remainder and quotient parity have distinct roles. No Lonely Runner conservativity assertion is used.
- [March product law from layering](https://github.com/eliottcassidy2000/math/blob/6fb60073d1d337499e10f6c655db1b9d83070d56/05-knowledge/results/product_law_from_layers.out) retains a sign in a product over layers. Here the product of the fold signs is a telescoping parity instead; no tournament path count is imported.
- [March signed Hamilton-path skeleton](https://github.com/eliottcassidy2000/math/blob/a0d13501ecd348fdfbfeee9677f49de44e20860a/03-artifacts/drafts/signed-hp-permanent-skeleton.md) distinguishes an exact signed count from its universal congruence. The distinction here is an exact seam versus a circular obstruction.

## Direct replay

```js
function frame(x,m,tolls){
 let j=Math.floor(x/m),j0=j,r=x%m,s=0;
 if(!r)throw Error("zero residue");
 for(const h of tolls){
  j=j>=h?j-h:h-j-1; s+=h;
 }
 const parity=(j0+j+s)&1;
 return {j,parity,x:m*j+(parity?m-r:r)};
}
function rows(a){const out=[a];while(a.length>1){a=a.slice(1).map((v,i)=>Math.abs(v-a[i]));out.push(a);}return out;}
const words=[[43,47,53,59,61],[547,557,563,569,571]];
const prime=n=>n>=2&&!Array.from({length:Math.floor(Math.sqrt(n))-1},(_,i)=>i+2).some(d=>n%d===0);
for(const [i,p] of words.entries()){
 const q=[];for(let n=p[0];n<=p.at(-1);n++)if(prime(n))q.push(n);
 if(q.join()!==p.join()||p.map(n=>n%6).join()!=="1,5,5,5,1")throw Error("prime run");
 const g=p.slice(1).map((x,k)=>(x-p[k])/2), v=rows(g);
 const L=frame(g[0],3,[1,0]),R=frame(g.at(-1),3,[1,0]);
 if(L.j||R.j||Math.abs(L.x-R.x)!==1-i||v.at(-1)[0]!==1-i)throw Error("seam");
}
let checks=0;
for(let m=2;m<=12;m++)for(let x=1;x<4*m;x++)if(x%m)
 for(let a=0;a<8;a++)for(let b=0;b<8;b++)for(let c=0;c<8;c++){
  const w=[a,b,c];
  const y=w.reduce((j,h)=>Math.abs(j-m*h),x);
  if(frame(x,m,w).x!==y)throw Error("fold");
  checks++;
 }
console.log(checks);
```
