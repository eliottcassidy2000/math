# The odd forced-companion core has an exact fourteen-phase map

**PROVED count formula; finite actual witnesses.** Let d and r=2d+1>217 be odd primes with r≡11 mod 24. On a prime input P>r with P≡1 mod 840, consider the companion row \(X=(P+r)/4=3dT\), where T is prime and distinct from 3,d,P. This is the forced odd core of the [227 minus-phase example](https://github.com/eliottcassidy2000/each-problem/blob/9ca27785640d4011d97880825ce1da57abc94bca/erdos-242/forced-collision-minus-phase-two-exits.md), but **we do not require P≡−1 modulo r**. There are exactly fourteen algebraic success phases modulo r for this core. Four give two unordered decompositions and ten give one. All other phases give zero in this particular row, not zero in the conjecture.

## Quotient the neutral move before counting targets

The factorization \((rY-PX)(rZ-PX)=(PX)^2\) counts each unordered decomposition by a reciprocal pair of centered exponent vectors. There is no fixed point at target −1. Since \(X\equiv P/4\) and \(d\equiv-1/2\), the remaining prime satisfies \(T\equiv Pd/3\bmod r\). With exponents \(i,j,k,l\in\{-1,0,1\}\) on \(P,d,3,T\), the centered factor therefore reads
\[
 P^{u}d^{v}3^w,\qquad (u,v,w)=(i+l,j+l,k-l).
\]
This is the exact all-phase neutral relation: the fiber over \((u,v,w)\) has size
\[
 m(u,v,w)=\max\!\bigl(0,\ 3-\max(0,u,v,-w)+\min(0,u,v,-w)\bigr).
\]
It counts allowed values of l by intersecting four integer intervals. Inversion negates all exponents and swaps the u>0 and u<0 fibers. This is a [marked fiber read](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/marked-register-cross-topic-index.md): just merging the neutral direction into one yes/no mark would lose the distinction between one and two decompositions.

At r≡11 mod24, −1 is nonsquare, 2 is nonsquare, and 3 is square. Thus d=−1/2 and 3 are both squares, so **even u cannot hit −1**. The only u values left are ±1; select u=1 to count each unordered decomposition once. Consequently
\[
 C(P,r)=\sum_{v=-1}^{2}\sum_{w=-2}^{1}
 m(1,v,w)\,\mathbf 1_{P\equiv-d^{-v}3^{-w}\bmod r}.
\]
Two corners have zero weight; the four pairs \(v\in\{0,1\},w\in\{0,-1\}\) have weight two; the other ten nonzero pairs have weight one. The fourteen classes are distinct for \(r>217\): a collision would give \(2^{v-v'}3^{w'-w}\equiv\pm1\bmod r\); after clearing negative exponents the two positive integers have product at most \(2^3 3^3=216\), with sum ≤217, and unique factorization rules out equality unless the phases were the same pair.

## Actual examples, with an admissible lift for every phase at 227

For d=113, r=227, the double-count phases are **2, 6, 224, 226**. The single-count phases are **18, 38, 114, 115, 151, 152, 191, 215, 218, 223**. Verified actual hard-progression inputs in this core are:

| P | T | P mod 227 | Exact number |
|---:|---:|---:|---:|
| 234361 | 173 | 97 | 0 |
| 7543201 | 5563 | 218 | 1 |
| 43707721 | 32233 | 6 | 2 |

For this pair \(P=1356T-227\); the hard progression is \(T\equiv33\bmod70\). Prescribing any nonzero P phase modulo 227 fixes a nonzero T phase modulo 227. On the combined T progression the T and P forms are admissible: both are units at 2,5,7,227 (the frozen primes); every other prime exceeds two and excludes at most two roots. Thus every listed phase, including the zero-count phases, occurs infinitely often **conditional on Dickson**, with the two forms prime. The finite examples and the count formula are unconditional. This is about a specified forced core, not an exclusion of decompositions at this residual for other factorizations.

~~~js
const r=227n,d=113n;
const prime=n=>{if(n<2n)return false;for(let q=2n;q*q<=n;q++)if(n%q===0n)return false;return true;};
function pow(a,n) {
 if(n<0){let b=1n;while(a*b%r!==1n)b++;a=b;n=-n;}
 let z=1n;for(;n;n--)z=z*a%r;return z;
}
const V=new Map();
for(let v=-1;v<=2;v++)for(let w=-2;w<=1;w++){
 const m=3-Math.max(0,1,v,-w)+Math.min(0,1,v,-w);
 if(m){const x=(r-pow(d,-v)*pow(3n,-w)%r)%r;if(V.has(x))throw Error("phase collision");V.set(x,m);}
}
if(([...V].filter(([,n])=>n===2).map(([v])=>Number(v)).sort((a,b)=>a-b).join())!=="2,6,224,226"||V.size!==14)throw Error("map");
for(const [P,T,want] of [[234361n,173n,0],[7543201n,5563n,1],[43707721n,32233n,2]]){
 const X=(P+r)/4n,N=P*X,D=[1n], C=new Set();
 if(!prime(P)||!prime(T)||P%840n!==1n||X!==3n*d*T)throw Error("seed");
 for(const q of [P,d,3n,T])for(const a of D.slice())D.push(a*q,a*q*q);
 for(const a of D){const b=N*N/a;if((N+a)%r||(N+b)%r)continue;
  const Y=(N+a)/r,Z=(N+b)/r;if(4n*X*Y*Z!==P*(X*Y+X*Z+Y*Z))throw Error("identity");
  C.add((Y<Z?[Y,Z]:[Z,Y]).join());
 }
 if(C.size!==want||(V.get(P%r)??0)!==want)throw Error("count");
}
~~~
