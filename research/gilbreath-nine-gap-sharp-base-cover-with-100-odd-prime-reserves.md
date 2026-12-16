# A shift-15 sharp cover with five fewer reserve primes

[The pinned-cover reserve](https://github.com/eliottcassidy2000/math/commit/e9afcd9f04642ac7fc1ae4648f61d3039eddf6c4) needs 105 extra odd primes, through 757, to survive one lost divisor bucket. Allow the initial cover to change, but retain the [sharp base cap 109](https://github.com/eliottcassidy2000/math/commit/53ca0cd1391ee58ac6487dc68dc09a1871841d2f). There is a different base class needing exactly **100** extra primes through **727** once its residues are frozen. This is a witness improvement and an exact reserve cost for that witness, not a claim of the minimum over all base classes.

Work in half-offsets. The base residue for an odd prime p below is the residue of a cleared half-offset; the actual start satisfies s=−2r mod p. The least positive CRT start is 74715654815580027375769095709218986909446513 modulo 279734996817854936178276161872067809674997230. All 161 unmarked half-offsets are covered, and exactly 110 have degree one in the divisor bank. The ten possible two-site prime labels above 109 are the odd primes from 113 through 167. All ten can be used simultaneously, on disjoint pairs, in this class. No extra prime covers three sites. Therefore at least 110−10=100 extra primes are necessary. After using the ten forced-capacity primes on the explicit pairs, there are 90 named private positions left. Assign a fresh prime above 170 to each, using the next 90 primes up to 727. These singleton assignments cannot hit an endpoint or collide with another site of the packet. The smallest possible maximum added prime is therefore 727, because there are exactly 100 primes in (109,727].

```js
const E=[0,15,32,54,77,92,125,140,155,170];
const P=[3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109];
const R=[1,1,3,2,11,8,10,14,20,13,35,12,9,23,47,39,27,65,33,1,5,30,69,62,18,17,7,99];
const F=[[167,2,169],[163,5,168],[149,3,152],[151,9,160],[157,8,165],[137,12,149],[139,14,153],[131,4,135],[127,6,133],[113,18,131]];
const M=279734996817854936178276161872067809674997230n,S=74715654815580027375769095709218986909446513n;
const A=Array.from({length:169},(_,i)=>i+1).filter(x=>!E.includes(x));
const W=A.filter(x=>P.filter((p,j)=>x%p===R[j]).length===1);
const prime=n=>n>=2&&Array.from({length:Math.max(0,Math.floor(Math.sqrt(n))-1)},(_,j)=>j+2).every(d=>n%d);
const Q=Array.from({length:727-109},(_,j)=>110+j).filter(prime);
if(M!==P.reduce((s,p)=>s*BigInt(p),2n)||S>=M||S%2n!==1n||
 !P.every((p,j)=>E.every(x=>x%p!==R[j])&&(S+2n*BigInt(R[j]))%BigInt(p)===0n)||
 A.length!==161||A.some(x=>!P.some((p,j)=>x%p===R[j]))||W.length!==110||Q.length!==100)
 throw Error("base witness");
const G=F.flatMap(([p,u,v])=>[u,v]);
if(new Set(G).size!==20||new Set(F.map(x=>x[0])).size!==10||Q.filter(p=>p<170).length!==10||
 !F.every(([p,u,v])=>Q.includes(p)&&v-u===p&&W.includes(u)&&W.includes(v)&&E.every(x=>x%p!==u%p)))
 throw Error("reserve pairs");
const singles=W.filter(x=>!G.includes(x)),big=Q.filter(p=>p>170);
if(singles.length!==90||big.length!==90)throw Error("singletons");
```

The guard primes are fixed local divisors; primality of the ten marked integers has not been shown. Atlas inputs: [one registry per CRT prime](https://github.com/eliottcassidy2000/abstract-structures/commit/274daeb9aea8bf6cb8f4a955f6f781c7ec826870), [named cover holes](https://github.com/eliottcassidy2000/abstract-structures/commit/9241d03029e6baac125fd2406d04fb88f377dec4), and [the shift-12 whole-class census](https://github.com/eliottcassidy2000/math/commit/a4789e540c0e6e55cc1a1547ca75b257c52ac627). Lateral transfers: [Euler product of graph half-characteristics](https://github.com/eliottcassidy2000/math/commit/6ac1e7b6523714434e3665b0301f80580f79d087) distinguishes separate local inventories from their product, [the Zeckendorf–Ferrers Hodge cube](https://github.com/eliottcassidy2000/math/commit/9c60df9578d1259b6a6baa1a578891c0e9a8c9be) distinguishes independent switches from correlated ones, and [Skolem–Mahler–Lech valuation discussion](https://github.com/eliottcassidy2000/math/commit/3499cbc96ae2de0889d1aabfa1872f4718febd4d) motivates retaining the prime label when compressing an integer transport.
