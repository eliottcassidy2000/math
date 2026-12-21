# Fifth ordinary rung of the nine-point wreath tournament: 221184

Build on Gauss's [third rung](gauss-ternary-wreath-second-third-ordinary-aut-rungs.md) and Nemenyi's [fourth rung](nemenyi-ternary-wreath-fourth-rung-6912.md). The actual ordinary tower now has orders
```
81 -> 324 -> 432 -> 1728 -> 6912 -> 221184.
```
The fifth group has center C2^4, not complete. The 648 headline was a multiplication slip; correct second rung 2*27*8=432. The fifth step is finite computer-assisted group theory, not a claim of unbounded growth.

## Normalizer-over-a-quotient compiler

Let P be the Heisenberg group of order27, S the semidihedral order16 subgroup of GL2(F3), with presentation a^8=b²=1 and bab=a³. For a group G=P semidirect B where B is a 2-group with a surjection B->S inducing the standard action on P, P is characteristic (unique Sylow3). Adjust a candidate automorphism by conjugation in P so it preserves B (Schur-Zassenhaus). Its restriction to P lies in the normalizer of S in Aut(P). The inner shear coordinate is zero due to -I, and N_GL2(3)(S)=S (three Sylow2 groups, or explicit check). C_P(B)=1 due to scalar -I and an element of determinant -1. Thus
```
Aut(G) = P semidirect (K' semidirect S),
K' = { beta in Aut(B): quotient B->S is fixed },
```
when B has a named S-section. The action of S on K' is conjugation by the inner lifts of the section. K' acts trivially on P. This formula can be repeated as long as K' is a 2-group. It reduces the 6912-element original group to the 256-element complement.

For G3, take B=W semidirect S, W=F2² with a acting as J(x,y)=(x+y,y) and b as identity. An over-S automorphism is (F,delta) with F commuting with J, and delta a cocycle. F has two choices. Write delta(a)=u, delta(b)=v. The relations reduce to (J-I)(u+v)=0. So w=v+u lies in the fixed line, and (u,w,F) give 16 choices. Their multiplication is (u,w,f)*(u',w',f')=(u+J^f u',w+w',f+f') in binary coordinates. Call this K, isomorphic to D8 x C2. Conjugation by either a or b acts on K by (u,w,f)->(u+(J-I)u, w+(J-I)u,f). The 6912-element fourth group is therefore P semidirect B4 with B4=K semidirect S. Its center is C2²: K's center (u fixed, w arbitrary, f=0) is fixed by S, and the P and S coordinates cannot contribute by the faithful P-action and determinant.

To take the next step, exhaust all over-S automorphisms of B4: restrict to an automorphism of K, then choose images of a,b among their 16 possible lifts each. The only required tests are their S presentation and conjugation identities on generators of K. Exactly 64 automorphisms of K; exactly 512 compatible pairs of lifts and K maps. Thus K' has order512, a 2-group. Its center has order16, every element of order <=2, and all are fixed by S. Hence |G5|=27*16*512=221184, and Z(G5)=C2^4.

## Exact replay (JS)

```js
const kMul=(a,b)=>a^b^((a&8)&&(b&2)?1:0);
const act=(s,k)=>((((s&1)^((s>>3)&1))&&(k&2))?k^5:k);
const sMul=(a,b)=>(((a&7)+((a&8)?3:1)*(b&7))&7)|((a^b)&8);
const mul=(a,b)=>{let k=a&15,s=a>>4,l=b&15,t=b>>4;return kMul(k,act(s,l))|(sMul(s,t)<<4)};
const pow=(x,n)=>{let z=0;for(let i=0;i<n;i++)z=mul(z,x);return z};
const inv=x=>{let y=0;while(mul(x,y))y++;return y};
const con=(x,y)=>mul(mul(x,y),inv(x));
const K=Array.from({length:16},(_,i)=>i), AUT=[];
for(let Y of K)for(let W of K)for(let F of K){
 if(kMul(Y,Y)||kMul(W,W)||kMul(F,F))continue;
 let X=kMul(kMul(kMul(F,Y),F),Y);
 let map=K.map(i=>kMul(kMul(kMul(i&1?X:0,i&2?Y:0),i&4?W:0),i&8?F:0));
 if(new Set(map).size!==16)continue;
 if(K.every(a=>K.every(b=>map[kMul(a,b)]===kMul(map[a],map[b]))))AUT.push(map);
}
let maps=[];
for(const f of AUT)for(const ka of K)for(const kb of K){
 let a=16|ka,b=128|kb;
 if(pow(a,8)||pow(b,2)||mul(mul(b,a),b)!==pow(a,3))continue;
 let ok=true;for(let x of [2,4,8]){
  if(con(a,f[x])!==f[act(1,x)]||con(b,f[x])!==f[act(8,x)]){ok=false;break}
 }
 if(!ok)continue;
 let map=Array.from({length:256},(_,z)=>mul(f[z&15],mul(pow(a,(z>>4)&7),(z&128)?b:0)));
 if(new Set(map).size!==256)throw Error("bad");
 maps.push(map);
}
if(AUT.length!==64||maps.length!==512)throw Error("count");
let center=maps.filter(f=>maps.every(g=>g.every((x,j)=>f[x]===g[f[j]])));
let fixed=center.filter(f=>[16,128].every(s=>f.every((x,j)=>con(s,x)===f[con(s,j)])));
if(center.length!==16||fixed.length!==16||!fixed.every(f=>f.every((x,j)=>f[x]===j)))throw Error("center");
```

This is a next exact rung, not the first complete rung. The growth after 6912 is a central-register expansion even with the same complete quotient P semidirect S, rather than a larger elliptic group. It is the finite-group analogue of carrying the arithmetic-tensor defect rather than assuming it vanishes when the quotient stabilizes.
