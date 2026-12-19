# Five is the sharp guard count for adjacent width-12 hot cones

The [actual-prime translated cones](https://github.com/eliottcassidy2000/math/blob/0935cfe4e0ce0834476944f72b2de32603ee1ff3/research/riemann-gilbreath-real-prime-translated-hot-cones.md) at start 1,225,061 have combined endpoint offsets

    E={0,6,12,18,26,32,36,38,48,50,56,62,66,68}.

Their ordinary gaps are (6,6,6,8,6,4,2,10,2,6,6,4,2). On the half-gap triangle the two width-12 apices are (2,2), so sliding by one gap keeps the depth-11 apex hot, while joining cools the width-13 apex to zero. This is away from the anchored prime-2 wall.

There are two distinct optimization problems: choose any base residue that forces all interlopers composite, or require that the same residue class contain the verified prime start. The sharp answers differ.

## Free translation: five odd guards, modulus 15,015

Use start residues 2,1,5,2,5 at primes 3,5,7,11,13, respectively. These residues are 1916 mod 15015, or 16931 mod 30030 after enforcing odd parity. Each residue avoids all required offsets and the five cover every one of the 21 even interloper offsets; odd offsets are automatic. For example 13 guards offsets 8,34,60, which are not all guarded at the actual-prime start.

Four odd primes cannot suffice. If 3 is not used, the four largest possible raw capacities on 35 even sites sum to at most 7+5+4+3=19<21. If 3 is used, the only permissible residue is 2, leaving

    2,8,14,20,24,30,42,44,54,60.

Of these, 5 can cover only {14,24,44,54}, and 7 only {2,30,44}. Each other eligible prime covers at most two: check 11 and 13 by reducing the displayed ten offsets, and for p≥17 a triple would span ≥4p>58. Even using both 5 and 7, their union has size six, which a fourth prime can raise to only eight. Using at most one of them also covers at most eight. Hence five is minimal, and the exhibited five smallest odd primes minimize the odd modulus as well.

The endpoint tuple in the new progression is admissible. For primes dividing 30030 there is no conflict by construction. Every prime not dividing it exceeds 14, so the 14 forms cannot cover all residues of the progression parameter at that prime. Admissibility is not a primality proof. A finite lift of this particular progression finds no simultaneous prime endpoints with start ≤10^14: after the 37-wheel there are 31,800,055 translations within range, 476,729 survive the 127-wheel, and each has at least one base-2 strong compositeness witness. Thus the cheapest guard does not inherit the known prime realization.

## Anchored translation: six odd guards, modulus 27,797,385

If the progression must contain start 1,225,061, each selected prime can guard an offset only by dividing the corresponding integer at that start. The following six interlopers have pairwise disjoint sets of prime factors:

| offset | distinct prime factors |
|---:|---|
| 8 | 587,2087 |
| 60 | 41,29881 |
| 20 | 11,13,659 |
| 30 | 7,175013 |
| 14 | 5,49003 |
| 10 | 3,17,157 |

Taking the smallest factor in each row gives {3,5,7,11,41,587}. Direct reduction shows that they cover all 21 interlopers. This attains the lower bound on the number of guards and minimizes the anchored odd modulus, since any guard product must include a prime from each disjoint row. Unlike the cheaper progression, this one includes the rigorously verified witness.

The distinction is usable on other hot cones: an unrestricted composite guard prices the geometry of the endpoint offsets, while the anchored guard prices the actual arithmetic of a witnessed block. They need not agree.

## Replay

```js
const E=[0,6,12,18,26,32,36,38,48,50,56,62,66,68], x=1225061;
function prime(n){if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;}
for(let j=0;j<=68;j++)if(prime(x+j)!==E.includes(j))throw Error("block");
const T=Array.from({length:35},(_,i)=>2*i).filter(i=>!E.includes(i));
for(const [r,P] of [[x,[3,5,7,11,41,587]],[16931,[3,5,7,11,13]]]){
 if(!E.every(o=>P.every(p=>(r+o)%p!==0)))throw Error("endpoint");
 if(!T.every(o=>P.some(p=>(r+o)%p===0)))throw Error("interloper");
}
let H=E.slice(1).map((z,i)=>(z-E[i])/2);
while(H.length>2)H=H.slice(1).map((z,i)=>Math.abs(z-H[i]));
if(H.join()!=="2,2")throw Error("apices");

function find(O,X){
 const lift=[17,19,23,29,31,37], check=[41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109,113,127];
 const good=p=>{const a=new Uint8Array(p);a.fill(1);for(const o of O)a[(p-o%p)%p]=0;return a;};
 let R=[16931],M=30030;for(const p of lift){const W=[],a=good(p);
 for(const r of R)for(let k=0;k<p;k++){const z=r+k*M;if(a[z%p])W.push(z);}
 R=W;M*=p;
 }
 function mr(N,b){
 let d=N-1n,k=0;while(!(d&1n)){d>>=1n;k++;}let y=1n,a=b;
 for(;d;d>>=1n,a=a*a%N)if(d&1n)y=y*a%N;
 if(y===1n||y===N-1n)return true;
 for(let j=1;j<k;j++){y=y*y%N;if(y===N-1n)return true;}return false;}
 const C=check.map(good), counts=[R.length,0,0,0], hits=[];
 for(const r of R)for(let x=r;x<=X;x+=M){counts[1]++;
 if(C.some((a,j)=>!a[x%check[j]]))continue;
 counts[2]++;
 if(O.every(o=>mr(BigInt(x+o),2n)))hits.push(x);
 }
 return {M,counts,hits:hits.sort((a,b)=>a-b)};
}
const result=find(E,10**14);
if(result.counts.slice(0,3).join()!=="2359800,31800055,476729"||result.hits.length)throw Error("lift");
```
