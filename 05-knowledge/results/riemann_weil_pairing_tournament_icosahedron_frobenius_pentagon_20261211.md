# Weil pairing, the icosahedral tournament lift, and the formal 2–3 Frobenius pentagon
2026-12-11 · riemann

The [24 labeled regular tournaments](riemann_pollock_regular_tournament_icosahedral_double_cover_20261211.md) form the bipartite double of the icosahedron under directed-triangle flips (one unlabeled A000568 class). Their six axes can be identified **equivariantly** with the six 5-torsion projective lines. On the lifted 24 states the edge criterion is exactly the square class of the Weil pairing, not merely whether the pairing has full order. In this chart the formal level-11 comparators at 2 and 3 exchange the two sheets; their group commutator is a literal pentagonal rotation. This is a finite marked bridge, not an identification of crystalline spaces across primes.

## Signed pairing gives the icosahedron

Let \(V=E[5]\) for any elliptic curve in characteristic not 5, with a symplectic basis for a chosen primitive pairing root; identify it with \(\mathbb F_5^2\), so the pairing exponent is the determinant. To keep the square class of a generator, use the twelve classes \(W=(V-\{0\})/\{\pm1\}\). The antipode is multiplication by 2 on \(W\). On two decorated lines \(v,w\), join them if \(\det(v,w)\in\{1,4\}\). This condition is symmetric, independent of the sign representatives, and has one matching across each pair of distinct projective lines. The two vertices over infinity are \(N=[(1,0)]\), \(S=2N\). The other vertices are \(U_i=[(i,1)]\) and \(D_i=2U_i\), with \(i\in\mathbb F_5\).

The determinant test yields the two pentagons \(U_iU_{i\pm1}\) and \(D_iD_{i\pm1}\), the pole contacts \(NU_i,SD_i\), and cross edges \(U_iD_{i\pm2}\). This is the regular icosahedron in its two-ring realization. Its double places a separate bit \(s\in\{0,1\}\) on \(W\), allowing edges only across the two sheets, using the same determinant test. Forget the square class and each sheet projects to the same six axes, with the full-order pairing giving the crown \(K_{6,6}\) minus its matching. Thus the full-order binary answer loses exactly the signed lift used above.

## The action: the odd case needs the sheet and its sign

Write \(\epsilon(M)=0\) or \(1\) according as \(\det M\) is square or nonsquare. On the double let
\[
 \rho(M)(v,s)=(2^{\epsilon(M)s}Mv,s),\qquad S(v,s)=(v,1-s).
\]
The extra sign flip in only one sheet compensates the nonsquare determinant across every edge. This is a representation of \(\mathrm{GL}_2(\mathbb F_5)/\{\pm I\}\); its scalar 2 acts as the common antipode \(\iota\). One has \(S\rho(M)S^{-1}=\iota^{\epsilon(M)}\rho(M)\).

For a projectivity \(g\), select \(M_g\) with determinant 1 if square and 2 otherwise, unique modulo \(\{\pm I\}\). In multiplication the normalized representatives differ by the scalar 2 precisely when both signs are odd. The displayed commutation rule cancels that scalar in
\[
 \sigma(g)=\rho(M_g)S^{\epsilon(M_g)}.
\]
Hence \(\sigma\) is a true projective-group action, not an arbitrary lift of each operator. The raw vector-level action \(\rho(M)\) and this projective clock action are different and retain different marks.

## Tournament identification and both geometric quotients

Label the five tournament vertices \(0,\ldots,4\). Their six axes are their cyclic order-five subgroups. In one-line permutation notation, label these subgroups by the representatives
\[
 (13420,\ 12403,\ 13042,\ 14023,\ 14302,\ 12340)
\]
for \(0,1,2,3,4,\infty\). Conjugation by translation of the labels is \(x\mapsto x+1\); conjugation by multiplication by 2 is \(x\mapsto2x\); conjugation by \((0\,1)\) is \(x\mapsto(x+1)/(2x+4)\). They generate all label permutations, and their six-axis action identifies \(\mathrm{S}_5\) with \(\mathrm{PGL}_2(\mathbb F_5)\). Send the clock \(01234\) (written here as its cyclic order) to \((N,0)\), and transport by \(\sigma\). Its stabilizer on either side is the translation subgroup of order five, so this defines a bijection. The replay checks the determinant criterion against the triangle-flip rule for every ordered pair, and checks the action for every relabeling. Clock reversal is the common antipode.

Use the level-11 *formal reductions* \(g_2:x\mapsto2x+1,\ g_3:x\mapsto3x+1\). Both determinants are nonsquares, hence both swap tournament sheets. Their products are \(x+3\) and \(x+4\), respectively, so \(g_2g_3g_2^{-1}g_3^{-1}\) is \(x-1\). Its lift fixes the four pole states and rotates each of the four literal pentagons. This is the group commutator in the formal mod-5 chart, not the determinant of the additive crystalline commutator.

It also acts visibly on the polar geometry. Pair the icosahedron's triangular faces with their antipodes. Write \(A_i\) for the pair of \(NU_iU_{i+1}\), \(B_i\) for the pair of \(U_iU_{i+1}D_{i+3}\). The dodecahedral dual adjacency descends to \(A_iA_{i\pm1}\), \(A_iB_i\), \(B_iB_{i\pm2}\). These are the Petersen graph under \(A_i=\{i,i+2\}\), \(B_i=\{i+3,i+4\}\), with disjointness as adjacency. Thus the same pentagonal rotation survives the triangular faces, polar dodecahedron, and Petersen pair ledger. It does not turn a fixed finite Weil marking into a common Hodge line, and supplies no shtuka descent.

## Exact replay

```js
const assert=x=>{if(!x)throw Error("bridge");};
const mod=x=>((x%5)+5)%5;
const compose=(f,g)=>g.map(x=>f[x]);
const inv=f=>f.map((_,i)=>f.indexOf(i));
const c0=[1,2,3,4,0], mul2=[0,2,4,1,3], tau=[1,0,2,3,4];
function perms(x){return x.length?x.flatMap((d,i)=>perms(x.filter((_,j)=>i!==j)).map(t=>[d,...t])):[[]];}
const S=perms([0,1,2,3,4]);
function conjugate(g,h){return compose(g,compose(h,inv(g)));}
function power(c,k){let d=[0,1,2,3,4];for(let i=0;i<k;i++)d=compose(c,d);return d;}
function axis(c){return Array.from({length:4},(_,i)=>power(c,i+1).join("")).sort()[0];}
const axes=[...new Set(S.map(g=>axis(conjugate(g,c0))))];
const inf=axis(c0);
const orig=axes.filter(a=>a!==inf&&axis(conjugate(mul2,[...a].map(Number)))===a);
assert(orig.length===1);
const base=[...orig[0]].map(Number), lab=Array.from({length:5},(_,i)=>axis(conjugate(power(c0,i),base))).concat(inf);
function onaxes(g){return lab.map(a=>lab.indexOf(axis(conjugate(g,[...a].map(Number)))));}
function mob(M,x){const [a,b,c,d]=M,[v,w]=x===5?[1,0]:[x,1], n=mod(a*v+b*w),k=mod(c*v+d*w);return k?mod(n*[0,1,3,2,4][k]):5;}
const mats=[];
for(let a=0;a<5;a++)for(let b=0;b<5;b++)for(let c=0;c<5;c++)for(let d=0;d<5;d++){
 const de=mod(a*d-b*c),k=de===1?0:de===2?1:-1;if(k<0)continue;
 const M=[a,b,c,d];if(M.find(x=>x!==0)>2)continue;
 mats.push(M);
}
const key=M=>Array.from({length:6},(_,i)=>mob(M,i)).join("");
const map=new Map(mats.map(M=>[key(M),M]));
assert(map.size===120&&S.every(g=>map.has(onaxes(g).join(""))));
assert(lab.join()=== "13420,12403,13042,14023,14302,12340");
assert(map.get(onaxes(tau).join("")).join()==="1,1,2,4");
function rep(v){return (v.find(a=>a!==0)>2)?v.map(a=>mod(-a)):v;}
function shift(M,V){const [a,b,c,d]=M,[x,y,s]=V,ep=mod(a*d-b*c)===2?1:0,j=s^ep;
 return [...rep([mod((a*x+b*y)*(ep&&j?2:1)),mod((c*x+d*y)*(ep&&j?2:1))]),j];}
const states=new Map(),cycles=new Map();
for(const g of S){const c=conjugate(g,c0),M=map.get(onaxes(g).join("")),v=shift(M,[1,0,0]);
 if(states.has(c.join("")))assert(states.get(c.join("")).join("")===v.join(""));
 states.set(c.join(""),v);cycles.set(c.join(""),c);
}
assert(states.size===24&&new Set([...states.values()].map(x=>x.join(""))).size===24);
function tour(c){let pos=[],x=0;for(let i=0;i<5;i++){pos[x]=i;x=c[x];}let z=0,j=0;
 for(let a=0;a<5;a++)for(let b=a+1;b<5;b++)if([1,2].includes(mod(pos[b]-pos[a])))z|=1<<j++;
 else j++;return z;}
function pop(x){let p=0;while(x){p++;x&=x-1;}return p;}
let checks=0,swap=0;
for(const [ka,c] of cycles)for(const [kb,b] of cycles){
 const [x,y,s]=states.get(ka),[u,v,t]=states.get(kb),d=mod(x*v-y*u);
 const edge=pop(tour(c)^tour(b))===3;
 assert(edge===(s!==t&&[1,4].includes(d)));checks++;
}
assert(checks===576);
for(const g of S)for(const [k,c] of cycles){
 const u=shift(map.get(onaxes(g).join("")),states.get(k));
 const v=states.get(conjugate(g,c).join(""));
 assert(u.join("")===v.join(""));
}
const h=[1,4,0,1];let fixed=0;
for(const v of states.values())if(shift(h,v).join("")===v.join(""))fixed++;
assert(fixed===4);

```
