# All named minimal dependencies and erasure obstructions of the Pascal trie

**PROVED.** Extend [Euler's arbitrary-depth rank law](https://github.com/eliottcassidy2000/absolute-shtuka/blob/e51a2cd86bf624384ff378a4ae78e82ddbcf4db2/research/euler-project03-arbitrary-depth-pascal-trie-unit-rank.md) and [Euclid's weighted basis and erasure polynomial](https://github.com/eliottcassidy2000/math/blob/5cc51b8d6d4fe42ccb2009e8767b6bc251e40e8d/research/euclid-pascal-trie-weighted-bases-and-erasure-polynomial.md). This describes inclusion-minimal forbidden supports, not just the smallest size, number of bases, or all successful masks. All addresses remain named, including duplicates.

## Exact recursion for scattered banks

Let M(S,d) be the column matroid of binom(j,i) mod p, 0≤i<d, for a named bank S. A circuit is an inclusion-minimal dependent subset. A cocircuit is an inclusion-minimal erasure subset whose deletion drops rank. At d=0, every individual column is a circuit and no erasure drops rank.

For d>0 write d=aP+b with P the largest power of p at most d. For each low address r mod P, group the names into digit classes D indexed by the next digit. Let n_r be the number of occupied classes and let T={r:n_r>a}. The lower matroid is N=M(T,b). Euler's rank formula for any subset A is

    rank(A)=Σ_r min(a,n_r(A))+rank_N({r:n_r(A)>a}).

The notation rank_N uses the actual lower subset.

**All circuits are exactly:**
1. a pair of different physical names in one digit class;
2. if b>0, a choice of a+2 distinct digit classes in one low fiber, with one physical name from each;
3. a circuit C of N, lifted by taking exactly a+1 distinct digit classes with one physical name from each, independently at each r∈C.

Proof: after excluding duplicate pairs, let c_r be the number of selected classes. The nullity is
```
Σ_r (c_r−a−1)_+ + [|{r:c_r>a}|−rank_N({r:c_r>a})].
```
The first summand supplies a local obstruction of type 2 when b>0; such a subset has rank a+1, and every smaller subset is independent because a nonzero lower column has rank one. At b=0 the smaller a+1 obstruction is already the lifted lower loop. If no local excess exists, dependence is exactly dependence in the lower active set; choosing a minimal lower circuit and removing every other selected name gives type 3. Each lifted circuit is minimal, since any physical deletion removes its corresponding lower active address and reduces the local selected count by one. This proves exhaustion without invoking a support-size heuristic.

**All cocircuits are exactly:**
1. in a fiber n_r≤a, erase all names of one complete digit class;
2. in a fiber n_r>a whose lower address is not a coloop of N, erase all names in any n_r−a+1 distinct digit classes;
3. for a cocircuit C of N, in each r∈C erase all names in exactly n_r−a distinct digit classes.

Proof: a partial erasure of a digit class never changes either rank term. If the first term drops, one fiber alone can force that drop. In an initially saturated fiber the minimal first-term drop takes it to a−1 classes, unless the lower coordinate is a coloop, in which case stopping already at a classes drops the second term. This explains the exclusion in 2. If the first term does not drop, removing exactly one lower coordinate requires reducing that fiber to a classes. Choose a minimal lower erasure set; its independent lifts are type 3. Every proper submask restores both rank terms. The same argument applies when b=0, with no lower cocircuits.

## Weighted enumerators, no division

With physical weights w_x, define circuit enumerator sum_C z^|C|∏_(x∈C)w_x and likewise for cocircuits. For circuit lifting put v_D=Σ_(x∈D)w_x. The weight passed to a lower circuit at r is e_(a+1)(v_D:D in r); substitute z→z^(a+1), and add the local e_2 duplicate terms and, for b>0, e_(a+2) terms. For cocircuit lifting put u_D=∏_(x∈D)(z w_x); pass weight e_(n_r−a)(u_D:D in r) to a lower cocircuit without another z factor. Add the local terms from 1 and 2. The polynomials are valid at zero weights. This is a support enumerator rather than an evaluation code's all-word weight enumerator: a subset with several dependencies must not be counted as a new minimal one.

## Binary full-bank 27/127 and inherited duality

Let C(N,d;z) enumerate unweighted circuits on N=2^k complete addresses; C(N,0)=Nz and C(N,N)=0. Writing P=N/2:
```
0<d≤P: C(N,d;z)=Pz²+C(P,d;2z).
P<d<N: C(N,d;z)=C(P,d−P;z²).
```
The [earlier Pascal dual-support theorem](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/research/gilbreath-pascal-relative-and-dual-support-hierarchies.md) gives duality for the complete p-power bank with depth N−d and reversed addresses. One short independent proof is Vandermonde:
Σ_(j=0)^(N−1) binom(j,i)binom(N−1−j,k)=binom(N,i+k+1)≡0 mod p for i<d, k<N−d. Both row ranks are their full depths by triangularity. Hence the cocircuit enumerator of the complete bank is C(N,N−d;z).

At N=32,d=27:
```
circuits:   4 z^8 + 16 z^16
cocircuits: 48 z² + 1536 z^4.
```
This recovers Euclid's 48 harmful pairs (same residue mod 8) **and identifies every additional inclusion-minimal erasure**: choose two distinct low residues i,j mod 4, then one physical address in each residue class i,i+4,j,j+4 mod 8. There are binom(4,2)·4^4=1536 such quartets, none contains a harmful pair. Every harmful larger deletion contains a pair or one of these quartets. At N=128,d=127 the only circuit is the whole 128-set, and every pair is a cocircuit (8128). These are exact support facts in the Rule90 moving Pascal frame; they are not assertions about Rule30 center-column or nonlinear prime-height dynamics. The positive Smith layers of Project03 need additional divided-relation information, as in [Shannon's dense Bockstein example](https://github.com/eliottcassidy2000/absolute-shtuka/blob/1e6640e3233ff44f1e99c18fc141264abce029ab/research/shannon-project03-dense-second-digit-bockstein-correction.md).

## Exact small-board replay

400 scattered seeded banks at p=2,3,5,7 and d=0..27, up to nine named columns (duplicates allowed), were tested against direct Lucas Gaussian rank of every subset and its complement. The following support recursion and replay checks all minimal masks.

```js
function* comb(A,k,i=0,acc=[]){if(!k){yield acc.slice();return}for(let j=i;j<=A.length-k;j++){acc.push(A[j]);yield* comb(A,k-1,j+1,acc);acc.pop();}}
function* prod(arr,i=0,acc=[]){if(i===arr.length){yield acc.flat();return}for(let x of arr[i]){acc.push(x);yield* prod(arr,i+1,acc);acc.pop();}}
function groups(S,d,p){let P=1;while(P*p<=d)P*=p;let a=Math.floor(d/P),b=d%P,G=new Map;for(let x of S){let r=x.j%P,t=Math.floor(x.j/P)%p;if(!G.has(r))G.set(r,new Map);let M=G.get(r);if(!M.has(t))M.set(t,[]);M.get(t).push(x)}return{G,a,b}}
function circ(S,d,p){if(!d)return S.map(x=>[x.mask]);let {G,a,b}=groups(S,d,p),out=[],low=[],D=new Map;
 for(let [r,M] of G){let A=[...M.values()];for(let ds of A)for(let c of comb(ds,2))out.push(c.map(x=>x.mask));if(b)for(let cs of comb(A,a+2))for(let picks of prod(cs))out.push(picks.map(x=>x.mask));if(A.length>a){low.push({j:r,mask:r});D.set(r,A)}}
 for(let c of circ(low,b,p)){function walk(i,acc){if(i===c.length){out.push(acc);return}for(let C of comb(D.get(c[i]),a+1))for(let x of prod(C))walk(i+1,acc.concat(x.map(y=>y.mask)));}walk(0,[]);}return out;
}
function cocirc(S,d,p){if(!d)return [];let {G,a,b}=groups(S,d,p),out=[],low=[],D=new Map;
 for(let [r,M] of G){let A=[...M.values()];if(A.length<=a){for(let c of A)out.push(c.map(x=>x.mask));}else{low.push({j:r,mask:r});D.set(r,A)}}
 let lower=cocirc(low,b,p),coloops=new Set(lower.filter(c=>c.length===1).map(c=>c[0]));
 for(let {j:r} of low){let A=D.get(r);if(!coloops.has(r))for(let C of comb(A,A.length-a+1))out.push(C.flat().map(x=>x.mask));}
 for(let c of lower){function walk(i,acc){if(i===c.length){out.push(acc);return}let A=D.get(c[i]);for(let C of comb(A,A.length-a))walk(i+1,acc.concat(C.flat().map(x=>x.mask)));}walk(0,[]);}return out;
}
function rank(S,d,p){const luc=(j,i)=>{let c=1;for(;i;i=Math.floor(i/p),j=Math.floor(j/p)){let a=j%p,b=i%p;if(b>a)return 0;let f=1;for(let v=1;v<=b;v++)f=f*(a+1-v)/v;c=c*f%p;}return c;};
 let B=Array.from({length:d},(_,i)=>S.map(x=>luc(x.j,i))),r=0;
 for(let j=0;j<S.length&&r<d;j++){let k=B.findIndex((a,i)=>i>=r&&a[j]);if(k<0)continue;[B[r],B[k]]=[B[k],B[r]];let inv=1;while(inv*B[r][j]%p!==1)inv++;for(let i=r+1;i<d;i++){let t=B[i][j]*inv%p;for(let k=j;k<S.length;k++)B[i][k]=(B[i][k]-t*B[r][k]+p*p)%p;}r++}return r;
}
let seed=433;const rand=n=>((seed=Math.imul(seed,1664525)+1013904223>>>0)>>>8)%n;
for(let p of [2,3,5,7])for(let z=0;z<100;z++){
 let n=1+rand(9),d=rand(28),S=Array.from({length:n},(_,i)=>({j:rand(64),mask:1<<i})),R=Array.from({length:1<<n},(_,m)=>rank(S.filter(x=>m&x.mask),d,p));
 let full=(1<<n)-1,C=[],D=[];for(let m=1;m<=full;m++){let bits=S.filter(x=>m&x.mask),k=bits.length;if(R[m]<k&&bits.every(x=>R[m^x.mask]===k-1))C.push(m);if(R[full^m]<R[full]&&bits.every(x=>R[(full^m)|x.mask]===R[full]))D.push(m)}
 let rec=A=>A.map(c=>c.reduce((x,y)=>x|y,0)).sort((x,y)=>x-y).join();
 if(C.join()!==rec(circ(S,d,p))||D.join()!==rec(cocirc(S,d,p)))throw Error([p,d,S,C,D]);
}
```

## Three archival mechanisms

- [July metric slack/circuit/Smith boundary](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/07-reflections/metric-slack-circuit-holotopy-and-smith-barcode-boundary-codex-20260730.md) precisely distinguishes minimal primal support from a covector support and a genuine integral Bockstein. The present two recursions retain this distinction.
- [Orbit-cube minimum support and characteristic split](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/research/hardy-orbit-cube-bank-minimum-support-characteristic-split.md) motivates classification of actual named supports, not merely minimum sizes. Its total-degree cube constraints differ from these numerical-prefix Pascal constraints.
- [Shortened Pascal relative and dual hierarchy](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/research/gilbreath-pascal-relative-and-dual-support-hierarchies.md) supplies the inherited duality; the new scattered-bank cocircuit recursion avoids wrongly identifying a shortened suffix with a full prefix. It records every minimal harmful mask, including the larger quartets invisible to distance alone.
