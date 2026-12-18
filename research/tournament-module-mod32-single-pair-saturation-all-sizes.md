# Mod-32 context signatures of a single equal-size module pair

Extend [Shannon's mod-16 single-pair saturation](https://github.com/eliottcassidy2000/math/blob/314b270887b8dc039f27358e272654f010b7edbd/research/tournament-module-single-pair-mod16-saturation-and-mod128-witness.md). At fixed size, the [mod-32 two-probe theorem](https://github.com/eliottcassidy2000/math/blob/e4ad3dc5596d3c0577c2fcb162b885045b2208fd/research/tournament-module-mod32-two-reads-mod64-new-cycle-bit.md) identifies a contextual difference with its compression polynomial evaluations (ΔP(1),ΔP(2)) modulo 32. The number of differences realized by **one actual pair**, at sizes 1 through 7, is `1,1,3,5,35,64,128`. Every even size ≥6 realizes all **64** algebraically allowed differences; every odd size ≥7 realizes all **128**. This is not merely a generated lattice result.

## The separate calibrator

Every first difference is even. For odd size the second difference is divisible by 4; for even size ≥6 it is divisible by 8. This follows by counting directed odd-cycle packings: a nonempty pack contributes 2^(number of cycles + contracted size) to P(2), and contracted size has the original parity.

For every odd residue of P(1) mod 32 there is a calibrator of size ≤7 whose ordinal padding to size 8 makes P(2)=0 mod 32. Padding by another transitive block multiplies P(z) by a power of z, so keeps this zero. For residues 1,3,5,...,31 respectively, the (size,upper-triangular mask) pairs are:
```
(1,0), (3,2), (4,4), (7,541736), (5,8), (5,12), (5,41), (5,40),
(6,16), (6,20), (7,672776), (6,24), (6,89), (6,80), (6,153), (6,146).
```
The size-seven examples provide the two residues not present on the shorter ledger.
 
## Second-coordinate reservoir

For odd n≥9, write C_l for the number of directed cycles of length l. The odd-cycle packing expansion gives
```
P(2)/4 ≡ C_n + 4 C_(n−2) (mod 8).
```
Only contracted sizes 1 and 3 can contribute. At size 1 the pack must be one spanning cycle, and at size 3 any pack with two or more cycles vanishes mod 32. Construct all residues as follows.

1. The transitive tournament and the ordinal sum of a tournament with exactly one directed spanning cycle on n−2 vertices and two singleton vertices give 0 and 4. A transitive tournament with its extreme arc reversed has just one spanning cycle.
2. For all four odd residues, blow up a directed triangle by a five-vertex tournament G, a singleton, and a transitive block of size n−6≥3. The singleton forces every spanning cycle to use each block in one run, so C_n=H(G). For cycles of length n−2 the singleton must remain: deleting it leaves the other blocks joined in one direction, and the surviving cycle is too long to fit inside either of them. Whenever two deleted vertices avoid the singleton, the other two blocks stay nonempty, and the number of cycle fills is odd by Rédei. Thus C_(n−2) mod 2 is constant across G. Use five-vertex masks 0,2,4,40 to attain H(G)≡1,3,5,7 mod 8.
3. For residues 2 and 6, use the four-vertex core of mask 22 and an additional block D that receives arcs only from vertex 3 of the core and beats the other three. Take D to be an ordinal sum of a three-vertex G and a transitive block (possibly empty), keeping total size n. In the core exactly two Hamilton paths end at 3 (0,2,1,3 and 2,1,0,3). A spanning cycle must use D as one run through the unique entering vertex, so C_n=2H(G). For length n−2 cycles, some core and some D must remain since neither contains n−2 vertices. Vertex 3 must remain to enter D, and every given deletion set contributes the fixed number of paths in the remaining core ending at 3 times an odd number of paths in the remaining D. Its parity is independent of G. Taking G transitive or cyclic supplies 2 and 6, in some order.

For even n≥8, take an ordinal sum of an odd (n−1)-vertex block and a singleton. Its P(2) mod 32 is 8 times the spanning-cycle count of the odd block modulo 4. The same one-entrance and singleton constructions on the odd block give counts 0,1,2,3 (using the transitive block, one reversed extreme edge, the four-vertex core with transitive D, and triangle substitution with a C3, respectively). Thus all four second coordinates occur. Subtracting a suitable calibrated module of the same size adjusts the first coordinate independently, proving single-pair saturation.

## Replay

Each candidate with seven vertices can be obtained by extending a canonical six-vertex tournament, so 56×64 extensions suffice for exactness. The code enumerates Hamilton paths by their terminal vertices, then counts two-path covers by taking the part containing vertex 0. The formula P(2)=2P(1)+2P_2 fixes normalization.
```js

function f(n,id){
 const N=1<<n,p=Array.from({length:N},()=>new Uint16Array(n)),H=new Uint32Array(N),a=Array(n).fill(0);
 let z=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++,z++)if(id>>z&1)a[i]|=1<<j;else a[j]|=1<<i;
 for(let i=0;i<n;i++)p[1<<i][i]=1;for(let s=1;s<N;s++)for(let i=0;i<n;i++)if(p[s][i]){H[s]+=p[s][i];let b=a[i]&~s;while(b){let u=b&-b;b-=u;p[s|u][31-Math.clz32(u)]+=p[s][i];}}
 let q=0;for(let s=1;s<N-1;s+=2)q+=H[s]*H[(N-1)^s];return [H[N-1],(2*(H[N-1]+q))%32];
}
function canon(n){
 const ps=[];function perm(a,b){if(!b.length){ps.push(a);return;}for(let i=0;i<b.length;i++)perm([...a,b[i]],b.filter((_,j)=>i!==j));}perm([],Array.from({length:n},(_,i)=>i));
 const I=Array.from({length:n},()=>Array(n).fill(0));let t=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)I[i][j]=I[j][i]=t++;
 const seen=new Uint8Array(1<<t),out=[];
 for(let u=0;u<seen.length;u++)if(!seen[u]){out.push(u);for(const p of ps){let w=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){const a=p[i],b=p[j];if((u>>I[a][b]&1)^(a>b?1:0))w|=1<<I[i][j];}seen[w]=1;}}
 return out;
}
function expand6(u,e){let s=0,p=0,r=0;for(let i=0;i<7;i++)for(let j=i+1;j<7;j++,s++){if(j===6){if(e>>r++&1)p|=1<<s;}else if(u&1<<((i*(11-i))/2+j-i-1))p|=1<<s;}return p;}
const D=[],cal=[],Q=canon(6);
for(let n=1;n<=7;n++){const S=new Set();const all=n===7?Q.flatMap(u=>Array.from({length:64},(_,e)=>expand6(u,e))):canon(n);
 for(const u of all){const [h,b]=f(n,u);S.add((h%32)*32+b);if(n<=6&&!cal[h%32])cal[h%32]=[n,u,h,b];}
 const F=new Set();for(const x of S)for(const y of S)F.add((((x>>5)-(y>>5))&31)*32+(((x&31)-(y&31))&31));
 D.push([n,S.size,F.size]);
}
if(JSON.stringify(D)!=="[[1,1,1],[2,1,1],[3,2,3],[4,3,5],[5,8,35],[6,21,64],[7,99,128]]")throw Error("small census");
cal[7]=[7,541736,...f(7,541736)];
cal[21]=[7,672776,...f(7,672776)];
for(let h=1;h<32;h+=2){const [n,w,H,B]=cal[h];if(H%32!==h||(B*(1<<(8-n)))%32)throw Error("calibrator");}
if([0,2,4,40].map(w=>f(5,w)[0]%8).join()!=="1,3,5,7")throw Error("odd reservoirs");
```
The precise coordinate is a substitution invariant. This does not imply that all bare Hamilton counts, or all absolute-shtuka gluing signatures, are attained.
