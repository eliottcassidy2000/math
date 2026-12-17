# The 32-phase clock has a genuine 97² pair-bank defect

At 16 phases the [17-primary defect has exponent exactly one](https://github.com/eliottcassidy2000/math/blob/197f105a98dfadfc19f53230827bb54fc681fd38/research/lonely-runner-kleene-frobenius-slice-repair.md#the-hidden-17-adic-depth-is-exactly-one). The next dyadic layer is different. Set n=32D with D a power of two and p=97. For a uniform antiperiodic sign mask, the pair-bank odd-primary component at 97 has the following exact distribution. Write a=(672/65536)^D and b=(32/65536)^D.
```
(Z/97²)^D     16 b
(Z/97)^(2D)   40 b
(Z/97)^D      16 a − 96 b
zero          1 − 16 a + 40 b
```

The first and second rows cannot be combined: they have the same total order but different exponents. An explicit short mask has plus signs exactly at indices 3,6,8 of its first half, and minus at the other first-half sites. It misses only root 28 mod 97, but its value at the lifted root 5072 is zero mod 97² and not mod 97³. Repeating that slice gives the first row at every width.

### Why the short census lifts

The [pair-bank cokernel](https://github.com/eliottcassidy2000/math/blob/860b65c2936249ef1f35962f7d26f5f9033c26f0/research/lonely-runner-dyadic-pair-cokernel-and-escaping-primes.md) presents the odd part by multiplication by the first-half sign polynomial, up to a unit, in the primitive clock factor. At p=97, v2(p-1)=5. For each lifted primitive 32nd root eta, Z_97[X]/(X^D-eta) is an unramified DVR of degree D: the order of 97 mod 32D is D, so the reduction is irreducible. In its free power basis, the polynomial coefficients are the short evaluations f_r(eta), one for each slice. Its valuation is the minimum of their individual valuations, so a loss of depth two requires *each* slice to lose depth two at the same root. Each block gives D copies over Z_97 of the cyclic prime-power order indicated by this minimum.

For a short mask, each of the 16 roots has 672 vanishing evaluations mod 97, and 32 vanish mod 97². No short mask vanishes at three roots or at one root mod 97³. Exactly 40 unordered root pairs can both vanish and each has 32 masks. Moreover a mask vanishing mod 97² cannot vanish at any other root. Independence of the D slices gives the four rows by inclusion–exclusion. In exponent labels relative to primitive root 19, the 40 pairs are the undirected Cayley edges on the odd residues mod 32 with ratio in {3,11,21,29,31}. Writing the odd units as ±3^j, j mod 8, identifies this graph with a doubled octagon C8[K2]: each opposite-sign pair is joined internally and all four edges join consecutive pairs of the octagon. Indeed 11=3⁻¹ mod 32. Its 40 edges split as 8 internal pairs and 32 inter-pair edges. This is a statement for uniformly random antiperiodic masks; it does not claim any rate among physical runner masks or a margin theorem.

### Exact replay

```js
const p=97, ps=[p,p*p,p*p*p];
const pow=(z,n,M)=>{let y=1;for(let i=0;i<n;i++)y=y*z%M;return y;};
const F=(m,z,M)=>{let t=0;for(let j=15;j>=0;j--)t=(t*z+(m>>j&1?1:-1))%M;return t;};
const E=Array.from({length:16},(_,i)=>2*i+1), roots=E.map(i=>pow(19,i,p));
const lift=(z,M)=>Array.from({length:p},(_,i)=>z+i*M).filter(t=>pow(t,16,p*M)===p*M-1);
const second=roots.map(z=>{const u=lift(z,p);if(u.length!==1)throw Error("2");return u[0]});
const third=second.map(z=>{const u=lift(z,p*p);if(u.length!==1)throw Error("3");return u[0]});
const hit=roots.map(()=>0), deep=roots.map(()=>0), pair=new Map();
for(let m=0;m<65536;m++){
 const V=roots.map((z,i)=>F(m,z,p)?-1:i).filter(i=>i>=0);
 if(V.length>=3)throw Error("3 roots");
 for(const i of V){
  hit[i]++;
  if(!F(m,second[i],p*p)){
   if(V.length!==1||!F(m,third[i],p*p*p))throw Error("depth");
   deep[i]++;
  }
 }
 if(V.length===2){const k=V.join();pair.set(k,(pair.get(k)??0)+1);}
}
if(hit.some(x=>x!==672)||deep.some(x=>x!==32)||pair.size!==40)throw Error("census");
for(let i=0;i<16;i++)for(let j=i+1;j<16;j++){
 const relation=[3,11,21,29,31].some(k=>(k*E[i])%32===E[j]);
 if((pair.get([i,j].join())??0)!==(relation?32:0))throw Error("pair");
}
const i=roots.indexOf(28);
if(second[i]!==5072||F(328,second[i],p*p)||!F(328,third[i],p*p*p))throw Error("witness");
```
