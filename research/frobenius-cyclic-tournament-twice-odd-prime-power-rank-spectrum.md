# Cyclic sheet tournaments on twice an odd prime power

Let the cyclic packet have 2m sheets, m=p^k with p odd prime. Orient all non-antipodal pairs translation-invariantly, with only the compulsory antipodal ties. Ranks are in characteristic zero. For p≥5 the exact rank spectrum is
```
p^k−1 + Σ_(j∈T) (p^j−p^(j−1)), where T is any subset of {1,…,k}.
```
For p=3 the same statement holds **except T={1}**. The singleton is excluded at every exponent, not just at 18 sheets. Thus at 54 sheets the ranks are 26,32,34,44,46,50,52; rank 28 is missing. At 50 sheets the ranks are 24,28,44,48.

## Upper restriction via two rows

By the [two-character split](https://github.com/eliottcassidy2000/math/blob/423b9524f2d444071d9108d13db7437be1267314/research/littlewood-frobenius-tournament-twice-odd-prime-skew-ranks.md), the two skew sign rows u,v on C_m have complementary supports on nonzero difference pairs, and the total rank is the sum of their ranks. Take one row w and project by summing coefficients in residue classes mod p^j. It vanishes at primitive p^j-roots exactly when the projected coefficients are constant on each fiber over mod p^(j−1): the polynomial of degree <p^j is divisible by Φ_(p^j)(X)=Σ_(h=0)^(p−1) X^(h p^(j−1)). Either all φ(p^j) modes are present or none.

Both rows cannot vanish on the same layer. In u+v, the coefficient projected to 0 mod p^j is even, because the diagonal is zero and the remaining members are an even number of odd integers. Every nonzero residue has odd coefficient. So the fiber over 0 mod p^(j−1) is not constant. Both constant modes vanish by skewness. This proves the subset-sum necessity; the weights are superincreasing so different subsets give different ranks.

At p=3, suppose only layer 1 were doubled. At the top, one row vanishes. On residues prime to 3 its sign entries are therefore constant on each fiber, so assignment to u or v is constant on each such fiber (the other row is its support complement). Induct downwards. If assignments on units are constant mod 3^j, then on each unit residue mod 3^j the projected coefficient of the assigned row is odd, and the other's is zero. Vanishing of one row at order 3^j forces these parities to be constant across each unit fiber over mod 3^(j−1). Hence assignment on units is constant mod 3^(j−1). At mod 3 the two unit residues are negatives and must be assigned to the same row. The other row is supported on multiples of 3 and contributes nothing at order three (all phases equal there and its coefficient sum is zero). This is the required contradiction, also covering k=1.

## Constructions attaining every remaining spectrum

A valuation shell v is the set x=p^v t with t a unit. A sign pattern on a shell that depends only on t mod p^d can contribute only on absolute orders at most p^(v+d), by summing over lifts. Its contribution on absolute orders ≤p^v is zero by skewness. Different shells cannot cancel active layers: at order p^j, the test is constancy within fibers over mod p^(j−1). A fiber with nonzero residue has one fixed valuation <j−1, so only its shell contributes. On the zero fiber, the nonzero children come from valuation j−1, while projected coefficients at zero itself vanish by skewness.

- **p≥5:** on shell v=j−1 put skew signs depending on t mod p. Assign all leading opposite pairs to u if j∉T. If j∈T, send at least one pair to each row; there are (p−1)/2≥2 pairs. Each nonzero such row contribution lives on layer j only. This selects T independently across layers.
- **p=3, ordinary shell:** assign everything to u, signs + on t≡1 mod 3 and − on its negative. This activates only layer v+1 in u.
- **p=3, double one layer j≥2:** replace the ordinary shell v=j−2 by a pattern on t mod 9. On t≡1,4,7 mod 9 put respectively +u,+v,−v, and reflect with opposite signs. At layer j−1 the row totals are 1 and 0 on the positive class. At layer j both distributions on the three children are nonconstant. Thus this enables exactly the intended extra layer, and all other activity goes to u.
- **p=3, double layer 1 as well:** let h≥2 be the smallest other member of T. On the unit shell consider t≡1 mod 3 and use modulus 3^h. Give u the lowest of the three lifts of each such residue mod 3^(h−1), and give v the other two. Use positive signs on this mod-3 class and antisymmetry on the other class. Layer 1 is active in both. The projected coefficients are constant within intermediate fibers, so layers 2,…,h−1 get no contribution; at layer h both distributions vary across the three lifts. Higher layers vanish. Use the previous ordinary and double-layer constructions for all remaining desired orders, which use other shells.

## Exact arithmetic replay

The replay checks every allowed pattern at p=3,5,7 and exponents through four, and independently enumerates all 256 labeled rows at 18 sheets. It compares integer projected coefficients, not numerical eigenvalues.

```js
function state(u,v,p,k){
 function active(w,d){let a=Array(d).fill(0);for(let i=0;i<w.length;i++)a[i%d]+=w[i];
  const h=d/p;for(let i=0;i<h;i++)for(let j=1;j<p;j++)if(a[i+j*h]!==a[i])return 1;return 0
 }
 return Array.from({length:k},(_,j)=>active(u,p**(j+1))+active(v,p**(j+1))).join("");
}
function census(p,k){
 const n=p**k,u=Array(n).fill(0),v=u.slice(),H=new Map();function f(j){if(j>(n-1)/2){const s=state(u,v,p,k);H.set(s,(H.get(s)??0)+1);return}for(let s of [-1,1]){u[j]=s;u[n-j]=-s;f(j+1);u[j]=u[n-j]=0;v[j]=s;v[n-j]=-s;f(j+1);v[j]=v[n-j]=0}}f(1);return H
}
function construct(p,k,T){
 const n=p**k,u=Array(n).fill(0),v=u.slice(),set=new Set(T);
 const special=p===3&&set.has(1)?Math.min(...T.filter(j=>j>1)):null;
 if(special===Infinity)throw Error("impossible singleton");
 for(let x=1;x<=((n-1)/2);x++){
  let t=x,e=0;while(t%p===0){t/=p;e++}
  let j=e+1,sgn=t%p<=p/2?1:-1,z=sgn>0?t:-t, row=u;
  if(p>=5){if(set.has(j)&&((z%p+p)%p)===1)row=v;}
  else if(e===0&&special!==null){
   const D=3**special, y=(z%D+D)%D;
   if(y>=D/3)row=v;
  } else if(set.has(j+1)&&j+1!==special){
   let a=(z%9+9)%9;
   if(a===4)row=v;
   if(a===7){row=v;sgn=-sgn;}
  }
  row[x]=sgn;row[n-x]=-sgn;
 }
 return state(u,v,p,k);
}
for(const p of [3,5,7])for(let k=1;k<=4;k++)for(let mask=0;mask<(1<<k);mask++){
 if(p===3&&mask===1)continue;
 const T=Array.from({length:k},(_,i)=>i+1).filter(i=>mask&(1<<(i-1)));
 const want=Array.from({length:k},(_,i)=>T.includes(i+1)?2:1).join("");
 if(construct(p,k,T)!==want)throw Error([p,k,mask,want,construct(p,k,T)]);
}
const expected=[["11",40],["12",120],["22",96]];
if(JSON.stringify([...census(3,2)].sort())!==JSON.stringify(expected))throw Error("18-sheet census");

```

This is graph information associated with a labeled cyclic packet. It does not determine any ordinary or Frobenius-equivariant lattice split.
