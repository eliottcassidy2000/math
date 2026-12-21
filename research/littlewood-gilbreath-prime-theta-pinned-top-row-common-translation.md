# Keep the three actual upper blocks; only 33 prime forms remain

In [Neményi's mixed-phase actual theta board](https://github.com/eliottcassidy2000/math/blob/f59e89aedc244bce431c21b9cc8304fb994b1abd/research/nemenyi-gilbreath-actual-prime-theta-board-three-torsion.md), pin the upper roots 1205491353271, 257042109091, 118168431421. Place the three lower roots at X_j+d with **one common integer d**. Use lower words 5423453436, 5423615436, 5423435436 in that order. This is integer additive placement with an actual row pinned, not the common-phase problem. The upper roots retain their distinct phases.

There is an explicit progression

    d = 6799986294983640 + 14299762385778870 n

on which every omitted lower site is provably composite and the remaining **33 prime forms are admissible**. The fixed primes on the upper row therefore reduce the variable requirements of the [66-form theta lift](https://github.com/eliottcassidy2000/math/blob/d82b2b9d3871898a9426d3eb6f4c1157496ee3f0/research/hadamard-gilbreath-prime-theta-four-guards-phase-repair.md) to 33. Dickson implies infinitely many completions of this actual upper row. No actual n that completes the board is claimed.

Replacing just the second upper root by the *other actual witness* 428961835531 makes the pinned-row lift impossible for all sufficiently large translations. The 33 retained constants then occupy all residue classes mod 13, so no common shift can avoid a composite prescribed site. Same gap tape, different arithmetic compatibility.

## Certificate

For these fixed upper roots the only admissible shift modulo 2,3,5 is zero. It handles all but 33 omitted sites. At each larger prime a legal residue for d is one avoiding the negatives of all retained constants; its guard mask is the set of omitted constants it makes divisible. One legal residue can be chosen per prime. The following CRT pins cover every omission:
```
(p, d mod p) = [[2,0],[3,0],[5,0],[7,3],[11,0],[13,5],[17,1],[19,14],[23,22],[29,18],[31,15],[37,8],[41,27],[47,1]]
```
These primes include all primes at most 33. For a prime dividing the step, the pins avoid every retained form. For every other prime the step is invertible and the 33 forms exclude at most 33 residue classes, fewer than that prime. Thus the single-variable tuple is admissible. All residues being guarded occur at positive integers larger than their guard primes for n≥0. For sufficiently large n the lower blocks are also disjoint from the upper blocks.

The sharp largest possible guard needed is **47** in the sense that 47 suffices and no fixed-guard assignment through 43 (hence any smaller prime ceiling) suffices. At ceiling 47, exactly eleven guards above 5 are necessary. The search branches on an uncovered hole, examining all still available prime/residue choices for it. A branch can skip primes that never guard anything; it cannot use two residues for the same prime. No bound on actual translates is inferred.

```js
const X=[1205491353271,257042109091,118168431421];
const words=["5423453436","5423615436","5423435436"];
const T=words.map(g=>{let a=[0];for(let x of g)a.push(a.at(-1)+Number(x)*2);return a;});
const K=T.flatMap((t,j)=>t.map(u=>X[j]+u));
function legal(p,A=K){return Array.from({length:p},(_,r)=>r).filter(r=>A.every(x=>(x+r)%p));}
for(const p of [2,3,5])if(legal(p).join()!=="0")throw Error("wheel");
const H=T.flatMap((t,j)=>Array.from({length:79},(_,u)=>u).filter(u=>!t.includes(u)).map(u=>X[j]+u)).filter(x=>[2,3,5].every(p=>x%p));
const P=[7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79];
const bit=i=>1n<<BigInt(i);
const rows=P.flatMap((p,k)=>legal(p).map(r=>[k,r,H.reduce((s,x,i)=>s|((x+r)%p===0?bit(i):0n),0n)]).filter(a=>a[2]));
function minimum(max){
 const C=H.map((_,i)=>rows.filter(a=>P[a[0]]<=max&&(a[2]&bit(i))));
 const seen=new Set();let best=Infinity, solution=[];
 function visit(U,B,A){if(!U){if(A.length<best){best=A.length;solution=A.map(a=>[P[a[0]],a[1]]);}return;}if(A.length>=best-1)return;
 const key=U+":"+B;if(seen.has(key))return;seen.add(key);
 let V=null;for(let i=0;i<H.length;i++)if(U&bit(i)){let L=C[i].filter(a=>!(B&(1<<a[0])));if(!L.length)return;if(!V||L.length<V.length)V=L;}
 for(let a of V)visit(U&~a[2],B|(1<<a[0]),A.concat([a]));}
 visit(bit(H.length)-1n,0,[]);return [best,solution];
}
if(H.length!==33||minimum(43)[0]!==Infinity||minimum(47)[0]!==11)throw Error("sharp guards");
const d=6799986294983640n,M=14299762385778870n,W=[[2,0],[3,0],[5,0],[7,3],[11,0],[13,5],[17,1],[19,14],[23,22],[29,18],[31,15],[37,8],[41,27],[47,1]];
if(W.reduce((m,[p])=>m*BigInt(p),1n)!==M||W.some(([p,r])=>d%BigInt(p)!==BigInt(r)))throw Error("CRT");
if(K.some(x=>W.some(([p])=>(BigInt(x)+d)%BigInt(p)===0n)))throw Error("retained form");
if(!H.every(x=>W.some(([p])=>(BigInt(x)+d)%BigInt(p)===0n)))throw Error("omitted site");
const alt=T.flatMap((t,j)=>t.map(u=>[X[0],428961835531,X[2]][j]+u));
if(legal(13,alt).length)throw Error("alternate row");
```
