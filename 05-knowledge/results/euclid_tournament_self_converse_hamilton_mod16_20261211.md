# The next Hamiltonian bit under a self-converse involution
2026-12-11 · Euclid

[Session 130](session130_blue_black_theorems_20261031/hamiltonian/PROOFS.md) counts fixed odd cycles q, two-cycle mirror orbits with intersecting supports i, and two-cycle mirror orbits with disjoint supports j. Here cycles are literal directed cyclic words. Its result is H≡1+2q+4i mod 8, where H counts directed Hamilton paths.

Let P be the number of **two-element mirror orbits of vertex-disjoint pairs of odd cycles**. Let K count a fixed odd cycle together with a disjoint mirror pair, with all three supports disjoint. Then
`H ≡ 1+2q+4i+8(j+P+K) (mod 16).`

Indeed [the odd-cycle collection formula](https://arxiv.org/html/2412.10572v3) has one term 2^r for each unordered set of r vertex-disjoint odd cycles; only r≤3 survives modulo 16. The count for r=1 is q+2i+2j. For r=2 it is j+2P: an involution-fixed pair either exchanges its members or fixes both, and the latter cannot occur because all fixed odd cycles contain the unique fixed vertex of the anti-involution. For r=3 the only possible fixed set is a fixed cycle plus an exchanged pair, counted by K; all remaining sets pair up. This proves the formula. At even order q=K=0. In particular independence of the three single-orbit totals does not remove interactions between two different cycle orbits.

## Centered cut bridge

At odd order let z be the fixed vertex and C_z count all odd cycles through z. Define B to be the sum of two quantities:
- for each fixed odd cycle C, the number of intersecting mirror pairs in the even complement T−V(C);
- for each nonfixed mirror orbit through z, the number of odd cycles in T−V(C) for either representative C.

The exact OCF deletion identity is H(T)−H(T−z)=2Σ_{C∋z} H(T−V(C)). For fixed C its complement has Hamilton count 1+4i mod 8 by S130. For exchanged C and C' the complements are converses and have equal H; their contribution modulo 16 is 4H≡4+8 times the number of odd cycles in one complement. Therefore H(T)−H(T−z)≡2C_z+8B mod 16. In the same notation as S130's exact insertion equality H(T)−H(T−z)=2 K_cut, this gives
`K_cut ≡ C_z+4B (mod 8).`
This is a congruence for the weighted insertion cut, not a claim of a tournament-spectrum characterization.

## Replay and separating examples

Fix ρ(v)=n−1−v. Enumerate one free bit for each upper-triangle pair (i,j) with i<j and i+j≤n−1, in lexicographic order, with bit 1 meaning i→j. Complete the other arcs by reverse-ρ. For n=3…7 this gives 4,16,64,512,4096 presentations, all checked by independent subset DP for H and directed-cycle enumeration for the formula.

At n=7 the decimal masks 17 and 21 have the same (q,i,j)=(6,10,2) but H=85 and 77, with P=2 and 1 and K=0. An additional 4096 masks at n=8 were checked; masks 10 and 17 have (q,i,j)=(0,4,2) but H=57 and 33, with P=3 and 0 and K=0.

```js
const check = n=>{const I=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(i+j<=n-1)I.push([i,j]);let cases=0,pairs=[];let family=new Map;for(let z=0;z<1<<I.length;z++){let E=Array.from({length:n},()=>Array(n).fill(0)),rho=i=>n-1-i;I.forEach(([i,j],k)=>{let v=z>>k&1;E[i][j]=v;E[j][i]=1-v;E[rho(j)][rho(i)]=v;E[rho(i)][rho(j)]=1-v;});let dp=Array.from({length:1<<n},()=>new Uint16Array(n));for(let i=0;i<n;i++)dp[1<<i][i]=1;for(let a=1;a<1<<n;a++)for(let i=0;i<n;i++)if(dp[a][i])for(let j=0;j<n;j++)if(!(a>>j&1)&&E[i][j])dp[a|1<<j][j]+=dp[a][i];let H=dp.at(-1).reduce((a,b)=>a+b,0);let C=[];
 function add(w,a){let r=[...w].reverse().map(rho),i=r.indexOf(Math.min(...r));C.push([w.join(""),r.slice(i).concat(r.slice(0,i)).join(""),a]);}
 function dfs(w,a){let x=w.at(-1),m=w[0];if(w.length>2&&w.length%2&&E[x][m])add(w,a);for(let j=m+1;j<n;j++)if(!(a>>j&1)&&E[x][j])dfs([...w,j],a|1<<j);}
 for(let i=0;i<n;i++)dfs([i],1<<i);let W=new Map(C.map(x=>[x[0],x])),q=0,i=0,j=0,J=[],F=[];for(let [a,b,u] of C){if(a===b){q++;F.push(u);}else if(a<b){let v=W.get(b)[2];if(u&v)i++;else{j++;J.push(u|v);}}}let a2=0,K=0;for(let l=0;l<C.length;l++)for(let m=l+1;m<C.length;m++)if(!(C[l][2]&C[m][2]))a2++;for(let f of F)for(let j of J)if(!(f&j))K++;let P=(a2-j)/2, pred=(1+2*q+4*i+8*(j+P+K))%16;if(H%16!==pred)throw Error(JSON.stringify({n,z,H,q,i,j,P,K}));let k=[q,i,j].join(",");if(family.has(k)&&family.get(k).H%16!==H%16&&pairs.length<5)pairs.push({first:family.get(k),second:{z,H,q,i,j,P,K}});else family.set(k,{z,H,q,i,j,P,K});cases++;}
return {n,cases,pairs,I};};
for(let n=3;n<=7;n++) console.log(check(n));
```
