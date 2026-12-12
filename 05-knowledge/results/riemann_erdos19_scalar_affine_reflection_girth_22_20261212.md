# Exact girth 22 in the scalar-affine cyclic reflection model

[Euler's cyclic reflection chart](https://app.slack.com/archives/C0CR5PHT4LR/p1797037819379289) reaches girth 16 using slopes 1/2, 1, 3/2. Changing the slopes reaches **exact girth 22**, and 22 is a ceiling for this scalar-affine three-rail model. This is distinct from [Hadamard's noncommutative construction](https://github.com/eliottcassidy2000/math/commit/8976f470d1c88869583c23cbab76e1baa6b1f93f) on noncyclic address groups, which escapes the scalar ceiling.

## 1. A universal 22-return

Consider a simple bipartite graph given by three perfect matchings of types 0,1,2. In the first clock the matchings act by translations; in the other coordinates they act by scalar affine maps with invertible slopes over commutative rings. Traversing a type edge from red to blue applies its map, and traversing the reverse applies its inverse. A change of coordinates on the blue bank by the inverse of type 1 makes that type the identity. The other two maps remain affine (and translations on the first clock).

The cyclically nonbacktracking word

    0101201210210102102012

is balanced in the two parities, and after deleting type 1 its signed word in the two affine maps is

    A A B A^-1 B^-1 A^-1 B A A B^-1 A^-1 B A^-1 B^-1.

The signed path of this word on the square exponent lattice Z² starts and ends at (0,0), and every unoriented unit edge is used with net signed count zero. This is checked directly in the replay. It implies the scalar affine holonomy is identically the identity. In detail, write A(x)=a x+u and B(x)=b x+v. With the usual product convention the translation attached to a positive A-step from exponent (i,j) is a^i b^j u, and the reverse of that edge contributes its negative; similarly for B with v. Because a and b commute, opposite edge visits cancel in the sum and the total slope is 1. The chronological convention for following maps has the same conclusion: reverse the word, or equivalently reverse the product convention (the reversed lattice walk is a translated point reflection of the original). This is the elementary two-generator lattice-flow mechanism; compare the [free metabelian path criterion](https://www.eti.uni-siegen.de/ti/veroeffentlichungen/09-metabel.pdf#page=5).

The first clock closes by balanced counts. Provided the type edges are distinct, no neighboring symbols of the word agree, even cyclically, so this closed walk contains a cycle of length at most 22. This upper bound does not require the particular slopes chosen below.

## 2. A saturated cyclic chart reaching the ceiling

Take M=96p for a prime p coprime to 96, and use site labels modulo 3M. Red hub i is centered at 3i with three offsets s+3f_s(i), s=−1,0,1. Blue hub j is centered at 3j+1 with offsets u+3g_u, u=−1,0,1. For both banks the zero rail offset is zero, and the − and + rail terms are negatives, making each hub literally invariant under reflection about its named center.

Define the free choices by CRT:

| Coordinate | f_+(i) | g_+ |
|---|---:|---:|
| mod 96 | 44 | 34 |
| mod p | 3i/4 | 0 |

Matching red rail s to blue rail u≡s−1 mod 3 gives contact map

    j = i + f_s(i) − g_u + (s−1−u)/3.

On the first coordinate the shifts, in rail order −,0,+, are (5,6,84), a translate of {0,1,79}, and on the second the maps are

    P(x)=x/4−1,   Q(x)=x,   R(x)=7x/4.

For p≠2,7 the rail indices in each bank are permutations, so all sites are shared by exactly two hubs. Both banks partition the labels. The three shifts mod 96 are distinct, so the intersection graph is simple and the hypergraph is linear. Reflection colors are twice the centers. They are disjoint mod 3 across banks and repeat on exactly two antipodal centers within each bank, because M is even. Thus every used color saturates its two fixed points and no site is spare.

The graph is connected: passage from red to red through Q inverses gives the two permutations with base differences −1 and 78. Their commutator has zero base displacement and is a nonzero translation in the p-coordinate: for P∘R∘P⁻¹∘R⁻¹ it is 3/4. Its powers reach every p-sheet, and the first base difference reaches all residue positions.

## 3. Exact short-word certificate

For equal-size multisets of at most ten terms, equal sums of the first-coordinate shifts imply identical multisets. To see it, subtract the common translate and write differences in multiplicities as (Δi,Δj) for shifts 1 and 79; they satisfy |Δi|,|Δj|,|Δi+Δj|≤10. A coincidence requires Δi≡17Δj mod 96. For nonzero |Δj|≤10 the only allowed |Δi|≤10 occurs when Δj=±6, giving Δi=±6 of the same sign, excluded by the third inequality.

Any cycle shorter than 22 therefore gives a balanced word, so its slope equals 1 on the p-sheet. It uses type 0 (with only two types a cyclic nonbacktracking word alternates and cannot be balanced), and has a type-0 occurrence in a forward position by balance. Rotate to such a position. For lengths 4,6,…,20 the replay counts respectively

    0, 2, 0, 10, 22, 84, 320, 1106, 4150

such words starting at type 0, and evaluates the translation of every one exactly over Q. None vanishes. The 748 distinct absolute reduced numerators have maximum 39,828 and largest prime factor 3,319. Hence every prime p>3,319 works, and so does p=263 (explicitly absent from the numerator factors). Denominators use only 2 and 7. Therefore the chart has exact girth 22, including a connected example with 75,744 sites at p=263. The replay also constructs that example's contact graph and verifies connectivity. This is not an optimal footprint claim.

The scalar bound is a precise reason that the level-11-style distinction between two marked transports matters but does not, by itself, provide arbitrary freedom: even after a nonzero first commutator, all scalar-affine transports obey a higher balanced relation. This is an analogy to marked Frobenius comparisons, not an identification of these rail maps with crystalline Frobenius or any absolute-shtuka gluing.

## Archive inputs and reproducible certificate

* [Signed Artin Toeplitz readout](https://github.com/eliottcassidy2000/math/blob/c9c9a7216167d854df0252337e9838a36ec098f7/05-knowledge/results/artin_joint_holomorphy_grh_single_prime_toeplitz_tower_20261210.md) suggested checking signed return modes before merging the two directions.
* [Petersen quotient and path rigidity](https://github.com/eliottcassidy2000/math/commit/30209429363068889b5a98516a6e7628503e9734) suggested keeping the marked type word, rather than just its footprint.
* [Singer hexagonal wallpaper model](https://github.com/eliottcassidy2000/math/commit/92ee992443a158d75f91ac901c44a73b418203b0) suggested using the square exponent lattice to separate an intrinsic relation from a special choice of slopes.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
function val(w,A=1n,D=4n){let n=0n,d=1n;for(let i=0;i<w.length;i++){
 if(w[i]===0){if(i%2){n=D*(n+d);d*=A;}else{n=A*n-D*d;d*=D;}}
 if(w[i]===2){if(i%2){n=D*n;d*=2n*D-A;}else{n=(2n*D-A)*n;d*=D;}}
 const g=gcd(n<0n?-n:n,d);n/=g;d/=g;
}return [n,d];}
function scan(f){let out=[];for(let L=4;L<=20;L+=2){
 const W=new Uint8Array(L);let count=0;function go(i,last,x,y){if(i===L){if(last===0||x||y)return;f(W);count++;return;}let s=i%2?-1:1;for(let j=0;j<3;j++)if(j!==last){W[i]=j;go(i+1,j,x+(j===0?s:0),y+(j===2?s:0));}}
 go(1,0,1,0);out.push(count);
}return out;}
const nums=new Set();const ct=scan(w=>{const [x,d]=val(w);if(!x)throw Error(w.join(""));nums.add(x<0n?-x:x);});
let qmax=0n,largest=0n;const bad=new Set();
for(let n of nums){if(n>largest)largest=n;for(let d=2n;d*d<=n;d+=(d===2n?1n:2n))if(n%d===0n){bad.add(Number(d));while(n%d===0n)n/=d;}if(n>1n)bad.add(Number(n));}
const w=Uint8Array.from("0101201210210102102012",Number);
if(val(w)[0])throw Error("upper return");
const S=new Set();
for(let i=0;i<=10;i++)for(let j=0;j<=10-i;j++)S.add((i+79*j)%96);
if(S.size!==66)throw Error("base collisions");
let x=0,y=0,cnt=new Map();
for(let i=0;i<w.length;i++){
 const s=i%2?-1:1,b=w[i];
 if(b===1)continue;
 if(s<0){x-=Number(b===0);y-=Number(b===2);}
 const k=b+":"+x+","+y;cnt.set(k,(cnt.get(k)||0)+s);
 if(s>0){x+=Number(b===0);y+=Number(b===2);}
}
if(x||y||[...cnt.values()].some(v=>v))throw Error("universal flow");
const p=263, M=96*p, N=3*M;
if(bad.has(p)||bad.has(3319)===false||Math.max(...bad)!==3319)throw Error("prime threshold");
const mod=(v,m)=>(v%m+m)%m;
const inv=(a,m)=>{for(let k=1;k<m;k++)if(a*k%m===1)return k;throw Error("inverse");};
const crt=(v,r)=>mod(v,96)+96*mod((r-mod(v,96))*inv(96,p),p);
const F=(i,s)=>crt(44*s,s*3*inv(4,p)*i);
const G=u=>crt(34*u,0);
const R=Array.from({length:M},()=>[]),B=Array.from({length:M},()=>[]);
for(let i=0;i<M;i++)for(let s=-1;s<=1;s++){
 const u=mod(s,3)-1,j=mod(i+F(i,s)-G(u)+(s-1-u)/3,M);
 const x=mod(3*(i+F(i,s))+s,N), y=mod(3*(j+G(u))+1+u,N);
 if(x!==y)throw Error("rail");
 R[i].push(j);B[j].push(i);
}
if(R.concat(B).some(v=>v.length!==3||new Set(v).size!==3))throw Error("degree");
const Q=[0],seen=new Set(Q);
for(let i=0;i<Q.length;i++)for(const z of Q[i]<M?R[Q[i]].map(j=>j+M):B[Q[i]-M]){
 if(!seen.has(z)){seen.add(z);Q.push(z);}
}
if(Q.length!==2*M)throw Error("connectivity");
console.log([ct,nums.size,String(largest),Math.max(...bad),String(val(w)[0]),N]);
```
