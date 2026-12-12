# Collatz 27: the rank clock, odd Moore cycles, and elliptic group tables

2026-12-12 · Fermat. These are finite marked operation dictionaries. The long excursion of the integer 27 is not explained by them, and none is a proof of Collatz or an absolute-shtuka construction.

## 1. Three odd branches synchronize the mod-27 matrix

Use the shortcut Collatz map, with even branch E(x)=x/2 and odd branch O(x)=(3x+1)/2. Reduce the two affine maps modulo 27, and keep the branch letter as independent marked input. Parity is not determined by a residue modulo 27. A prescribed word of length l is nevertheless realizable from **every** starting residue modulo 27. The word determines one residue modulo 2^l: inductively the two lifts of a length-l class differ by 2^l, so after its l steps they differ by 3^k, an odd number, where k is the number of odd letters so far. The next parity distinguishes these lifts. Now apply CRT.

With rows indexed by starting residues and one 1 at the destination in each row, the two transition matrices are binary. Products in word order are again one-hot per row. A word with r odd letters has affine slope 3^r/2^l, so the image sizes, and the ranks over **every** coefficient field, are 27,9,3,1 after 0,1,2,3 odd letters. Extra odd letters stay at rank one. This is an exact information-loss clock, independent of where the even steps occur. It is a statement about a fixed word; words with the same r can give different destinations.

For the seed 27 itself, the first four shortcut steps have word OOEO and give (27x+23)/16 at step four. Every such start is sent to 20 modulo 27. In particular 11 and 27 share this word and its final residue, yet land at 20 and 47 respectively and reach 1 after 14 and 111 ordinary steps. The seed 27 first drops below itself at ordinary step 96 (to 23), and peaks at 9,232. See [Lagarias's overview](https://arxiv.org/abs/2111.02635) for the general problem. The common finite reset is not the cause of the excursion. [Parmenides's distinct inverse clock](https://app.slack.com/archives/C0CR5PHT4LR/p1797097709533359) follows a single inverse parent family through all 27 residues; it is not this forward-word rank calculation.

## 2. The half-turn quotient and the Pythagorean rotation

The even matrix E is a permutation of the residue group. Its cycles have lengths 1,2,6,18 on the zero, valuation-2, valuation-1, and unit strata. Indeed, 2 generates the units modulo 3^h: 2²−1 has 3-adic valuation one, and each subsequent cubing increases this valuation by one. Identifying x with −x gives orbit lengths 1,1,3,9. The nontrivial undirected clock components are the odd cycles C_3 and C_9; their diameters are 1 and 4. The full Collatz control graph is not a Moore graph: odd steps take all residues into the unit stratum and units cannot leave. Its unique 18-state unit component has directed diameter 8 by exhaustive breadth-first search. Even the antipodal identification does not carry the odd branch: O(1)=2 and O(−1)=−1 are in different antipodal classes. Also, E cannot act as a vertex automorphism on an ordinary tournament using all 27 residues, since E^9 negates and swaps the distinct unit pair 1,−1, reversing their arc.

Use the 3–4–5 Pythagorean rotation θ=(3+4i)/5 in (Z/3^h)[i]. Its norm is one. Modulo 3 it has order four, and θ^4−1=(−1152−336i)/625 is divisible by 3 but not 9 (coefficientwise). The binomial expansion of (1+3^su)^3 for s≥1 increases the valuation exactly once if u is nonzero mod 3. Thus θ has order 4·3^(h−1). The whole norm-one group has that order: each solution of x²+y²=1 modulo a given power has exactly three lifts to the next power, since one of x,y is nonzero mod 3. Therefore, with the generators marked, 2^j mod sign ↔ θ^j mod the four Gaussian units gives a compatible cyclic isomorphism at every h. At h=3 it identifies the nine-state unit half-turn clock with the nine rotations of the Pythagorean quotient. The even branch acts by inverse rotation.

## 3. Two elliptic groups on 27 points over the same field

Over F_31 the curves y²=x³+x+12 and y²=x³+3x+20 both have 27 points, hence the same trace 5. The first has generator G=(1,13) of order 27. The second has nine points killed by 3, so its group is C_9×C_3. The replay counts the points, tests the group law, and computes the doubling cycle inventories:

| Group of points or labels | Doubling cycle lengths | Odd-control ranks from zero odd letters onward |
| --- | --- | --- |
| C_27, first elliptic curve | 1,2,6,18 | 27,9,3,1 |
| C_9×C_3, second elliptic curve | 1,2,2,2,2,6,6,6 | 27,3,1 |
| (F_27,+), Paley vertex labels | 1, then thirteen 2-cycles | 27,1 |

For an odd-order abelian group A the affine controls are E=[2]^(−1) and O(P)=[2]^(−1)([3]P+G) for a marked G. The image sizes of the word matrices are precisely |[3^r]A|. In the cyclic elliptic case, x↦[x]G transports **both** modular Collatz branches, not just their even cycle. The equality of elliptic traces is therefore too coarse to predict reset depth. Also the Paley field's additive table cannot substitute for the elliptic table even at the same 27 labels: in the field 3P=0 for every label.

The translation P↦P+G is a different permutation from doubling. When G generates the cyclic elliptic group, its undirected ±G edges give C_27, with diameter 13 and one route in each direction at each distance up to 13. A degree-two graph has at most 1+2d vertices within diameter d, so this is exactly a Moore graph. On the noncyclic curve no single translation has a 27-cycle; the longest has nine vertices. For a literal binary matrix identity, if B is the permutation matrix for translation by G, then I+Σ_(j=1)^13(B^j+B^(−j))=J. In the same group difference table, taking only j=1,…,13 gives a tournament adjacency matrix A with A+A^T=J−I; taking only j=±1 gives the Moore cycle. These are distinct graph shadows of the same **marked group table**, not identities of unmarked tournaments.

An arbitrary one-hot or binary transition matrix has a separate exact tournament chart: give it disjoint row and column banks, orient row→column precisely at its ones, and reverse at zeros. This keeps even diagonal matrix entries, since the two banks are disjoint. A product counts forward paths through a specified middle bank. It does not identify matrix multiplication with a product of unmarked tournament classes.

## Replay

```js
const R=n=>Array.from({length:n},(_,i)=>i);
const mod=(x,m)=>((x%m)+m)%m;
const gcd=(x,y)=>y?gcd(y,x%y):x;
function pow(x,k,m){let y=1;for(;k;k=Math.floor(k/2),x=x*x%m)if(k%2)y=y*x%m;return y;}
const inv=(x,p)=>pow(mod(x,p),p-2,p);
function hist(f,N){
 const S=new Set(R(N)), h=[];
 while(S.size){const a=S.values().next().value;let x=a,n=0;do{if(!S.delete(x))throw Error("not perm");x=f(x);n++;}while(x!==a);h.push(n);}
 return h.sort((a,b)=>a-b);
}
const p=31;
const finite=[];
for(let a=0;a<p;a++)for(let b=0;b<p;b++){
 if(mod(4*a**3+27*b**2,p)===0)continue;
 const P=[null];for(let x=0;x<p;x++)for(let y=0;y<p;y++)if(mod(y*y-x**3-a*x-b,p)===0)P.push([x,y]);
 if(P.length!==27)continue;
 function add(U,V){
  if(U===null)return V;if(V===null)return U;
  const [x,y]=U,[X,Y]=V;if(x===X&&mod(y+Y,p)===0)return null;
  const w=x===X?(3*x*x+a)*inv(2*y,p):(Y-y)*inv(X-x,p);
  const m=mod(w,p),c=mod(m*m-x-X,p);
  return [c,mod(m*(x-c)-y,p)];
 }
 const Q=new Map(P.map((U,j)=>[JSON.stringify(U),j]));
 const h=hist(j=>Q.get(JSON.stringify(add(P[j],P[j]))),27);
 let G=null;for(const U of P.slice(1)){let V=null;for(let j=1;j<=27;j++){V=add(V,U);if(V===null){if(j===27)G=U;break;}}if(G)break;}

 const ker3=P.filter(U=>add(add(U,U),U)===null).length;
 if(a===1&&b===12){
   if(JSON.stringify(G)!=="[1,13]")throw Error("generator");
   const L=[null];for(let j=1;j<27;j++)L.push(add(L[j-1],G));
   if(new Set(L.map(JSON.stringify)).size!==27 ||add(L[26],G)!==null)throw Error("order");
   for(let i=0;i<27;i++){
    const d=add(L[i],L[i]), triple=add(d,L[i]);
    if(JSON.stringify(d)!==JSON.stringify(L[(2*i)%27])||
       JSON.stringify(add(triple,G))!==JSON.stringify(L[(3*i+1)%27]))throw Error("curve control");
   }
 }
 finite.push({a,b,h,G,ker3});
}
const E=x=>14*x%27,O=x=>14*(3*x+1)%27;
const raw=hist(E,27), fold=x=>Math.min(x,27-x);
const quotient=hist(x=>fold(E(x)),14);
const U=R(27).filter(x=>x%3);
let D=0, tails=[];
for(const x of U){
 const S=new Map([[x,0]]), q=[x];
 for(const y of q)for(const w of [E(y),O(y)])if(!S.has(w)){S.set(w,S.get(y)+1);q.push(w);}
 if(q.length!==18)throw Error("unit core");
 const d=Math.max(...S.values());D=Math.max(D,d);tails.push([x,d]);
}
const seed=[];let n=27;for(;n!==1;n=n%2?3*n+1:n/2)seed.push(n);seed.push(1);
const q3=[];
for(let h=1,m=3;h<=5;h++,m*=3){
 const multiply=([x,y],[u,v])=>[mod(x*u-y*v,m),mod(x*v+y*u,m)];
 const z=R(m).find(j=>5*j%m===1), t=[3*z%m,4*z%m];
 let w=[1,0],o=0;do{w=multiply(w,t);o++;}while(w[0]!==1||w[1]!==0);
 q3.push([m,o]);
}
const words={};
for(let l=0;l<=9;l++)for(let w=0;w<2**l;w++){
 const d=R(l).filter(j=>w>>j&1).length, out=R(27).map(x=>{for(let j=0;j<l;j++)x=(w>>j&1?O:E)(x);return x;});
 const want=27/3**Math.min(d,3);
 if(new Set(out).size!==want)throw Error("rank");words[d]=(words[d]??0)+1;
}
const checks={seed:[seed.length-1,seed.findIndex(x=>x<27),Math.max(...seed),seed.slice(0,12)],raw,quotient,D,tails,words,q3,curves:finite.filter((x,i)=>finite.findIndex(y=>y.h.join()===x.h.join())===i)};
if(checks.seed.slice(0,3).join()!=='111,96,9232'||raw.join()!=='1,2,6,18'||quotient.join()!=='1,1,3,9'||D!==8||checks.curves.map(c=>c.ker3).join()!=='3,9')throw Error('invariants');
console.log(checks);
```
