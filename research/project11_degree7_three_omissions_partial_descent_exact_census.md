# Three omitted phases in degree seven: exactly three dual-packet classes

The [subclock omission test](https://github.com/eliottcassidy2000/absolute-shtuka/blob/60e1e92761dcd9a1eeeea8ead0f6edc8c4553152/notes/project11-frobenius-subclock-omission-exact-spectrum-20261215.md) uses a full subclock. An arbitrary set of three missing phases has a more selective signature. In E=F_(2^7), let B be a two-dimensional F_2 trace-annihilator of a rank-five scalar coefficient space. Among the 2,667 possible B, exactly 889 respond to each of the two cyclic Fano line systems, with no overlap, and 889 respond to neither.

Specifically, an omitted triple in the responsive Fano line system leaves **one** genuine F_2 output direction, and any other omitted triple leaves zero. This differs from the [full-rank fault price](https://github.com/eliottcassidy2000/absolute-shtuka/blob/280cbfbb78104be62e0e7ea507cb8dedc556dc5a/notes/project11-degree-seven-rank-three-frobenius-sharp-fault-banks.md): only four phase rows remain, so depth-five full recovery is never at issue.

## Exact criterion for a specified dual packet

Let M be the omitted triple and Φ_M(z)=(z^(2^i):i in M). By the trace lifting test, the surviving labels modulo B are the z for which Φ_M(z) belongs to the E-span of Φ_M(B). The two basis vectors of B have independent images: their ratio is outside F_2 and has exact degree seven, so any two distinct rows distinguish it. Consequently a unique projective linear relation annihilates the image of B. Its pullback is a binary linearized polynomial on the three omitted exponents. Its kernel contains B and consists precisely of all labels z passing the test.

If M is a progression, the Moore argument caps that kernel at dimension two, so none survive. If M is a Fano line, translate its exponents to either {0,1,3} or {0,2,3}. The polynomial's kernel has dimension at most 3 by its ordinary degree, and the [normalized orbit classification](https://github.com/eliottcassidy2000/math/blob/18fb0b63d7e3ed1b6887456d13beb14785d33c77/research/project11_degree_seven_binary_fano_exception_exact_census.md) identifies its possible three-spaces exactly as the appropriate scalar orbit. Thus B must be contained in one of the three-spaces from that orbit. Conversely containment there forces the actual unique projective relation to be its vanishing polynomial on M. The result is independent of the chosen line within one Fano system because each underlying kernel is Frobenius invariant up to scale.

## The two orbit families do not share a two-space

For K_1=ker(x^8+x²+x) and K_2=ker(x^8+x^4+x), each list of ratios of distinct nonzero vectors consists of 42 **distinct** values. In the first kernel, demanding that x and λx are in K_1 reduces to
```
(λ^8+λ²)x²+(λ^8+λ)x=0.
```
For λ≠1 this has at most one nonzero root. For K_2 the analogous expression uses x^4 and x, and the same conclusion follows because cubing is invertible on E^×. Therefore two different scalar copies within an orbit intersect in at most a base line. For the two different orbits we give an explicit finite certificate: the ratio minimal-polynomial bitmasks are
```
K_1: 131,171,191,193,213,253
K_2: 137,143,145,239,241,247.
```
The sets are disjoint. They may be reproduced using x^7+x+1 as the field modulus and multiplying the seven conjugate linear factors for each ratio; the code below also verifies the orbit containment counts. A two-space contained in both would give a common ratio, so this is impossible.

Each orbit has 127 scalar copies, each containing seven two-spaces. Thus exactly 127·7=889 dual packets respond to each line system. The total [7 choose 2]_2 is 2,667, giving the third class. For a fixed Fano triple, exactly one third of all dual packets leave a direction. For a uniformly chosen pair (dual packet, omitted triple), the survival probability is 2/15.

This moves between two archive ideas: [same-label missing-row duality](https://github.com/eliottcassidy2000/math/blob/53c105af1e6711ebbe9f86c79d167f1fcbd9df91/research/gilbreath_pascal_exact_complement_duality_20261215.md) and the [reducible cyclic packet's one-direction read](https://github.com/eliottcassidy2000/absolute-shtuka/blob/69df3c964b59e101144d7bfdbace897052e9ede8/notes/project11-cyclic-frobenius-primary-components-partial-descent.md). The new classification is for a specified model dual packet, not a distribution of the Lean-selected axis, not an integral lift, and not an equivalence to the Gilbreath wall.

```js
console.log((()=>{
const P=131,Q=128;
function f(a,b){let c=0;while(b){if(b&1)c^=a;b>>=1;a<<=1;if(a&Q)a^=P;}return c;}
function pow(a,k){let z=1;while(k){if(k&1)z=f(z,a);a=f(a,a);k>>=1;}return z;}
const K=[1,2,3].map(i=>Array.from({length:Q},(_,j)=>j).filter(x=>x&&!(pow(x,8)^pow(x,2**(i===1?1:2))^x))).slice(0,2);
const sets=K.map(W=>new Set(W.flatMap(x=>W.filter(y=>x!==y).map(y=>f(x,pow(y,126))))));
function minpoly(x){let w=[1],u=x;do{let z=Array(w.length+1).fill(0);for(let j=0;j<w.length;j++){z[j]^=f(w[j],u);z[j+1]^=w[j];}w=z;u=f(u,u);}while(u!==x);if(w.some(a=>a>1))throw Error();return w.reduce((a,b,i)=>a+(b<<i),0);}
let cert=sets.map(S=>[...new Set([...S].map(minpoly))].sort((a,b)=>a-b));
if(sets.some(S=>S.size!==42)||[...sets[0]].some(x=>sets[1].has(x)))throw Error("ratio collision");
const counts=new Map();
K.forEach((W,o)=>{for(let c=1;c<Q;c++){let V=W.map(x=>f(x,c)).sort((a,b)=>a-b);for(let i=0;i<7;i++)for(let j=i+1;j<7;j++){let B=[V[i],V[j],V[i]^V[j]].sort((a,b)=>a-b);if(V[i]===B[0]&&V[j]===B[1]){if(counts.has(B.join(",")))throw Error("multiple");counts.set(B.join(","),o);}}}});
let C=[0,0];counts.forEach(t=>C[t]++);
return {cert,orbitCounts:C,neither:2667-counts.size};
})());
```
