# All 18 hard-compatible cofactor shapes attain the three-count floor at 263

At d=131, r=263, use the hard simultaneous minus phase P≡1 mod 840, P≡−1 mod 131·263, and the exact forced baseline X=786U, gcd(U,786)=1. We classify which cofactor exponent shapes actually occur when the companion row has exactly three unordered decompositions.

The [signed-box classification](https://github.com/eliottcassidy2000/math/commit/adfac4dd6b1041493ab3609147ffa95d5e4f51eb) gives 26 formal shapes. As in the [mod-7 filter](https://github.com/eliottcassidy2000/math/commit/3d6520a44022278e4f794f0bfd11ad3ed196bfce), P=3144U−263 and P≡1 mod 840 force U≡5 mod 7. Since 5 generates the unit group modulo 7, the gcd of 6 and all the exponents must be 1. This eliminates the eight shapes (2), (2,2), (3), (3,3), (4), (4,2), (10), (15).

**Every one of the remaining 18 actually occurs.** Sixteen include an exponent-one coordinate, and **two** do not: (5) and (3,2). This corrects the one-nonlinear-shape tally in the [concurrent fifth-power result](https://github.com/eliottcassidy2000/math/commit/a2c78304eba3ced5f7a3eb6b5b6f5cfd9712230b). The independently found fifth-power prime agrees with that result. The other nonlinear shape is witnessed by
```
U = 601³ · 2621²,
P = 4688565583342818241.
```
Both witness types really have all three prescribed centered-ratio classes and no extras. No prime-tuple conjecture is used for existence of any of the eighteen.

For the sixteen shapes with an exponent one, the witness gives a conditional infinitude argument. Freeze the other factors, write U=Dq and choose q≡q₀ modulo 35·131·263 times the product of the other prime factors. The two linear forms q and 3144Dq−263 preserve the witness residues and the full count. At primes dividing the progression modulus both forms are units by the witness; at 2,3 the input form is a unit; elsewhere at most two roots are forbidden. Thus Dickson applies. The nonlinear shapes are not covered by fixing all but one factor in this argument.

The [joint occupancy card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/far-prime-joint-wheel-gap-occupancy.md) suggests keeping the new hard-phase register separate from its underlying factor-box occupancy. Here the residue test is necessary, while sufficiency for these exact 18 shapes comes from literal prime certificates, not from an assumed distribution.

## Exact replay

The 18 rows store exponents, cofactor primes, and a recursive Pocklington certificate for P. A primality certificate is [p, [[q,e,a,child],…]], with certified q^e factors of p−1 multiplying to a number greater than sqrt(p). Leaves are trial divided. The replay verifies every primality certificate, all forced residues and the **whole** exact divisor box for each prime. To verify exhaustiveness, apply the stated gcd filter to the linked signed-box replay. No probable-prime test is used in this verification.

```js
const assert=x=>{if(!x)throw Error("certificate failed");};
const gcd=(a,b)=>{a=a<0n?-a:a;while(b){[a,b]=[b,a%b];}return a;};
function pow(a,d,n){let r=1n;for(;d;d>>=1n,a=a*a%n)if(d&1n)r=r*a%n;return r;}
function trial(n){if(n<2n)return false;for(let b=2n;b*b<=n;b++)if(n%b===0n)return false;return true;}
function verify(c){
 const n=BigInt(c[0]);if(!c[1]){assert(n<10000n&&trial(n));return n;}
 let F=1n,seen=new Set();
 for(const [qs,e,as,child] of c[1]){
  const q=BigInt(qs),a=BigInt(as);
  assert(!seen.has(q)&&verify(child)===q&&e>=1);seen.add(q);F*=q**BigInt(e);
  assert((n-1n)%q===0n&&pow(a,n-1n,n)===1n&&gcd(pow(a,(n-1n)/q,n)-1n,n)===1n);
 }
 assert((n-1n)%F===0n&&F*F>n);return n;
}
const rows = [
[[1],["158611"],["498672721",[["59",1,"2",["59"]],["43",1,"2",["43"]],["13",1,"2",["13"]]]]],
[[1,1],["271","144061"],["122743429201",[["4870771",1,"2",["4870771",[["162359",1,"2",["162359",[["11597",1,"2",["11597",[["223",1,"2",["223"]]]]]]]]]]]]]],
[[1,1,1],["271","199","590399"],["100103789397361",[["1453307047",1,"2",["1453307047",[["242217841",1,"2",["242217841",[["1033",1,"2",["1033"]],["977",1,"2",["977"]]]]]]]]]]],
[[1,1,1,1],["271","199","151","140339"],["3593024921690401",[["213870531053",1,"2",["213870531053",[["127001503",1,"2",["127001503",[["10973",1,"2",["10973",[["211",1,"2",["211"]]]]],["643",1,"2",["643"]]]]]]]]]]],
[[2,1],["271","3181"],["734488140961",[["307451",1,"2",["307451",[["43",1,"2",["43"]],["13",1,"2",["13"]]]]],["79",1,"2",["79"]]]]],
[[2,1,1],["271","277","991493"],["63414787368132481",[["155653",1,"2",["155653",[["109",1,"2",["109"]],["17",1,"2",["17"]]]]],["25931",1,"2",["25931",[["2593",1,"2",["2593"]]]]]]]],
[[2,2,1],["271","607","929459"],["79073095088586219601",[["155812499",1,"2",["155812499",[["771349",1,"2",["771349",[["64279",1,"2",["64279",[["3571",1,"2",["3571"]]]]]]]]]]],["3553843",1,"2",["3553843",[["592307",1,"2",["592307",[["109",1,"2",["109"]],["19",1,"2",["19"]]]]]]]]]]],
[[3,1],["271","385331"],["24111507241547041",[["3872662613",1,"2",["3872662613",[["1789",1,"2",["1789"]],["313",1,"2",["313"]]]]]]]],
[[3,1,1],["271","151","356731"],["3370607699763180241",[["5715994606843",1,"2",["5715994606843",[["45432103",1,"2",["45432103",[["593",1,"2",["593"]],["113",1,"2",["113"]]]]]]]]]]],
[[4,1],["271","217111"],["3681641769291869041",[["1137067",1,"2",["1137067",[["27073",1,"2",["27073",[["47",1,"2",["47"]],["3",2,"2",["3"]]]]]]]],["536699",1,"2",["536699",[["1801",1,"2",["1801"]]]]]]]],
[[4,1,1],["271","373","49297"],["311809270714940365921",[["119434206163411",1,"2",["119434206163411",[["35866127977",1,"2",["35866127977",[["213488857",1,"2",["213488857",[["24917",1,"2",["24917",[["6229",1,"2",["6229"]]]]]]]]]]]]]]]]],
[[5,1],["271","880541"],["4046490957722835977041",[["693240778471",1,"2",["693240778471",[["1571",1,"2",["1571"]],["139",1,"2",["139"]],["89",1,"2",["89"]]]]]]]],
[[6,1],["271","2609521"],["3249818291666382452936641",[["585878731",1,"2",["585878731",[["9439",1,"2",["9439"]],["2069",1,"2",["2069"]]]]],["2292737",1,"2",["2292737",[["2239",1,"2",["2239"]]]]]]]],
[[7,1],["271","480341"],["162112771783830906724602001",[["1107083290069",1,"2",["1107083290069",[["1531",1,"2",["1531"]],["373",1,"2",["373"]],["157",1,"2",["157"]]]]],["12148027",1,"2",["12148027",[["1787",1,"2",["1787"]],["103",1,"2",["103"]]]]]]]],
[[8,1],["67","68711"],["87721738109516667056881",[["4414270499",1,"2",["4414270499",[["200648659",1,"2",["200648659",[["7949",1,"2",["7949"]],["601",1,"2",["601"]]]]]]]],["485123",1,"2",["485123",[["22051",1,"2",["22051",[["7",2,"2",["7"]],["5",1,"3",["5"]]]]]]]]]]],
[[9,1],["43","763957"],["1207167548853694909808881",[["2706868262053",1,"2",["2706868262053",[["309427099",1,"2",["309427099",[["178447",1,"2",["178447",[["29741",1,"2",["29741",[["1487",1,"2",["1487"]]]]]]]]]]]]]]]]],
[[5],["541831"],["146825599153870334510261754666481",[["3117438525449575751",1,"2",["3117438525449575751",[["12469754101798303",1,"2",["12469754101798303",[["325589021",1,"2",["325589021",[["206069",1,"2",["206069",[["51517",1,"2",["51517",[["53",1,"2",["53"]],["3",2,"3",["3"]]]]]]]]]]]]]]]]]]]],
[[3,2],["601","2621"],["4688565583342818241",[["1890794611943",1,"2",["1890794611943",[["12950648027",1,"2",["12950648027",[["1451",1,"2",["1451"]],["673",1,"2",["673"]]]]]]]]]]]
];
function centeredCount(A,E){
 let s=0;
 function go(i,y){
  if(i===A.length){if(y===262n)s++;return;}
  let z=pow(A[i],262n-BigInt(E[i]),263n);
  for(let j=-E[i];j<=E[i];j++,z=z*A[i]%263n)go(i+1,y*z%263n);
 }
 go(0,1n);return s/2;
}
const shape=new Set();
for(const [E,Q,c] of rows){
 shape.add(E.join(","));
 const qs=Q.map(BigInt),P=verify(c);
 assert(new Set(qs).size===qs.length&&qs.every(q=>trial(q)&&![2n,3n,131n,263n].includes(q)));
 const U=qs.reduce((u,q,i)=>u*q**BigInt(E[i]),1n);
 assert(P===3144n*U-263n&&P%840n===1n&&P%(131n*263n)===131n*263n-1n);
 assert(centeredCount([P,2n,3n,131n,...qs],[1,1,1,1,...E])===3);
}
assert(shape.size===18);
```
