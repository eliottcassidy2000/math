# Ternary seam residues recover what mod four cannot

For n≥5, let A be the signless four-arc seam matrix and x a labeled binary tournament. The [integral presentation](https://github.com/eliottcassidy2000/math/blob/5a805473ff95dd1dc17e1eb9cfaca6c042e39411/research/tournament_signless_seam_integral_torsion_and_marked_order8_20261215.md) has torsion C₄×(C₂)^(n−1), so its full column rank survives modulo 3. Thus ternary replies Ax mod 3 recover the labeled tournament outright, with **no exact sum**, even though residues mod 4 from every seam still leave the cut/converse exception. Fewer answer symbols can recover more because the two moduli preserve different information.

**Fixed vs adaptive.** With m=binom(n,2), exactly m fixed ternary seams are necessary and sufficient for all labeled binary inputs. Sufficiency is ordinary row rank over F₃; the [rooted basis plus one unrooted seam](https://github.com/eliottcassidy2000/math/blob/c1cd8ed93262121b51740a1fac1614615fbd63d5/research/tournament_rooted_seam_integral_basis_minimum_marked_reads_20261215.md) is explicit. If the queried matrix is rank-deficient, *any* nonzero kernel word has a representative with all coefficients 0, 1 or −1. Such a word is the difference of two binary tournaments, so no nonlinear decoder repairs the deficiency. This necessity argument is particular to modulus 3.

On five labels, with adaptivity **exactly eight ternary seam replies** are necessary and sufficient. The exact recurrence takes a list of candidate words and a mask of unused seams. Try a seam, partition by each of its three outcomes, and recurse on every nonempty part. A singleton is solved; with d reads left, 3^d is a safe cardinality cap. The depth-seven search fails (33,615 memoized nonterminal states considered); depth eight succeeds (709 in this traversal). This equals the [eight-read mixed mod-four/exact result](https://github.com/eliottcassidy2000/math/blob/221f691393e591fd4a8600339b19f80659daf5d6/research/tournament_mod4_adaptive_one_exact_full_reconstruction_eight.md), but never requests an exact value. The result is about clean replies, not error correction. Arbitrary non-binary orientations or different observers are different problems.

Exact Node.js replay:
```js
function test(depth){const E=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)E.push([i,j]);const S=[];for(let i=0;i<10;i++)for(let j=i+1;j<10;j++){let U=E[i],V=E[j];if(!U.some(x=>V.includes(x)))S.push(E.map(([a,b],k)=>((U.includes(a)&&V.includes(b))||(U.includes(b)&&V.includes(a)))?k:-1).filter(v=>v>=0));}
const A=[];for(let x=0;x<1024;x++){const q=S.map(r=>r.reduce((s,j)=>s+(x>>j&1),0));A.push(q);}

const memo=new Map();let nodes=0;
function F(C,R,d){if(C.length<=1)return true;if(d===0||C.length>3**d)return false;
const key=R+"/"+d+"/"+C.join(",");if(memo.has(key))return memo.get(key);nodes++;
const opts=[];for(let j=0;j<15;j++)if(R>>j&1){const B=[[],[],[]];for(const x of C)B[A[x][j]%3].push(x);if(B.filter(z=>z.length).length<2)continue;B.sort((a,b)=>b.length-a.length);opts.push([B[0].length,j,B]);}
opts.sort((a,b)=>a[0]-b[0]);for(const [_,j,B] of opts)if(B.every(z=>F(z,R&~(1<<j),d-1))){memo.set(key,true);return true}
memo.set(key,false);return false;}return [F(A.map((_,i)=>i),32767,depth),nodes];}
console.log(test(7),test(8));
```
