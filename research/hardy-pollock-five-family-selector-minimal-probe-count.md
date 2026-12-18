# The exact five-family read budget for a shared figurate index

The [three-family carry test](https://github.com/eliottcassidy2000/math/blob/14c9be1bd0c39ff9eee240804ef781e96f008886/research/pollock-three-family-shared-selector-exact-carry.md) reads the extra binary digit only on even indices. The two other solids read it on the complementary branch. This is a **shared index** question, not representability by sums or the [surjectivity of one octahedral selector](https://github.com/eliottcassidy2000/abstract-structures/blob/a4abb5af6ce93cf1c6d84fe1847a2b1763cb3ee5/abstract-concepts/octahedral-selector-support-and-prime-gap-named-read-budget.md).

Put F=(x³−x)/6 and B=x(x−1)/2. At the same x the five reads are T=F, O=4F+x, C=6F+x, I=15F−5B+x and D=27F−9B+x, with the tetrahedral index shifted by one. Read modulo m and recover x modulo the full period m gcd(m,6).

* At **even m**, exactly **three** named reads are necessary. (T,O,I) and (T,O,D) both suffice.
* At **odd m>1**, one read suffices precisely when m is a power of five (use I), or is squarefree with every prime factor 2 modulo 3 (use C). Otherwise two are necessary and (T,O) suffice.

## Exact binary lower bound

The older (T,O) register fixes x modulo m and the ternary carry, and detects the binary carry on even x. To see the missing branch, restrict to the local modulus q=2^a. Increasing x by q changes B by q/2 modulo q. The same change occurs in F for even x, and vanishes for odd x. In I and D the two terms cancel this carry for even x and retain it for odd x, so adjoining either completes the register. O and C see neither binary branch. These facts also rule out all two-read combinations except the pairs (T,I) and (T,D).

For e=5 or 9 write P_e=3eF−eB+x. Given F,P_e we also see H_e=x−eB. Its difference at x,y is
`(x−y)(e+2−e(x+y))/2`.
For equal parity, the second factor before division by two is odd, so equality modulo q forces equality modulo 2q. For opposite parity, equality of H_e forces x+y=s:=(e+2)/e modulo 2q. Equality of F then becomes the exact condition
`x²−sx+s²−1≡0 mod 2q`.
Modulo two both parities are roots; the derivative 2x−s is odd, so each lifts uniquely. The two roots are reflections x↔s−x, hence there is **exactly one collision pair** in each binary period for either candidate duo. For any even composite modulus, choose identical marks on all other prime-power registers by CRT (the local periods are pairwise coprime); the same binary collision still defeats two reads.

## Odd moduli

If 3 divides m, the full period exceeds m and one m-valued read is impossible. Otherwise work prime power by prime power for p≥5. Cubing is a permutation modulo p exactly when p is 2 mod 3, but it cannot permute all residues modulo any p^a with a≥2, since the nonunits 0 and p^(a−1) have the same cube. The reductions of T,O,D are cubics with nonzero depressed linear coefficient; so is I except at p=5. A depressed cubic X³+bX with b≠0 over such a field has a distinct collision: the conic x²+xy+y²=−b has p−χ_p(−3) points, and at most two are diagonal. Therefore none of these nonzero-linear cubics can be a permutation at the corresponding prime power. The remaining option is I at p=5, where it reduces to the identity and has unit derivative, hence permutes every 5-power. This gives the claimed one-read classification.

## Replay

```js
const T=x=>(x**3-x)/6,B=x=>x*(x-1)/2;
const read=x=>{const t=T(x),b=B(x);return [t,4*t+x,6*t+x,15*t-5*b+x,27*t-9*b+x];};
const gcd=(x,y)=>y?gcd(y,x%y):x;
function single(m){
 let n=m,s=m;while(s%5===0)s/=5;if(s===1)return true;
 for(let p=2;p<=n;p++)if(n%p===0){if(p%3!==2||n%(p*p)===0)return false;n/=p;}
 return true;
}
let classes=0,collisions=0;
for(let m=2;m<=240;m++){
 const P=m*gcd(m,6),rows=Array.from({length:P},(_,x)=>read(x).map(a=>a%m));
 let n=6;
 for(let mask=1;mask<32;mask++){
 const ix=Array.from({length:5},(_,i)=>i).filter(i=>mask>>i&1);
 const S=new Set(rows.map(r=>ix.map(i=>r[i]).join(",")));
 if(S.size===P)n=Math.min(n,ix.length);
 }
 const want=m%2===0?3:single(m)?1:2;
 if(n!==want||new Set(rows.map(a=>[a[0],a[1],a[3]].join(","))).size!==P)throw Error("min probes "+m);
 classes+=P;
}
for(let a=1;a<=15;a++)for(const j of [3,4]){
 const m=2**a,P=2*m,S=new Set();
 // BigInt on high binary periods, where the cubic exceeds Number precision.
 for(let x=0n;x<BigInt(P);x++){
   const f=(x**3n-x)/6n,b=x*(x-1n)/2n,p=j===3?15n*f-5n*b+x:27n*f-9n*b+x;
   S.add([f%BigInt(m),p%BigInt(m)].join(","));
 }
 if(S.size!==P-1)throw Error("unique collision");
 collisions++;
}
console.log({classes,collisions});
```
