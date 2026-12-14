# A mod-64 actual-prime alias and a conditional alias at every modulus

Input: [Ramanujan's mod-32 consecutive-prime collision](https://github.com/eliottcassidy2000/abstract-structures/commit/e6e3628b06cece0c81a71c193e57eb8d74aca979) and [Kantor's mod-8 comparison](https://github.com/eliottcassidy2000/math/commit/c57aafea51543587a7e4f1c54d2c415dbbf52b07). A live sign below means the mod-4 correction attached to a negative odd left-minus-right comparison, restricted to positions that can reach the apex by a Pascal-odd path.

## Unconditional: a mod-64 collision, with a different live position

These are two blocks of seven consecutive primes:
```
6742493, 6742507, 6742517, 6742553, 6742559, 6742577, 6742643
16548317,16548331,16548341,16548377,16548383,16548401,16548403
common mod-64 row: 29,43,53,25,31,49,51
```
The first five half-gaps are (7,5,18,3,9) in both, and the last is 33 or 1. Depth two reads (11,2,9,18) or (11,2,9,2). Depth three gives (9,7,9) or (9,7,7). Thus both reach cap two at depth four, with (2,2) or (2,0); the apices are 0 and 2. Their unique live mod-4 sign difference is at depth 3, offset 2 (offsets start at 0). This differs from the live depth-1 mark of the mod-32 example. It proves no minimality, and is not a statement about the prime-3 anchor.

## Conditional: a prescribed 14-prime construction works for every fixed modulus

Assuming Dickson's conjecture on admissible linear forms ([statement in the prime-tuples setting](https://academic.oup.com/imrn/article/2022/5/3561/5896974)), for every positive integer M there are infinitely many pairs of seven-consecutive-prime windows with identical ordered residues modulo M, distinct capped apices 2 and 0, and exactly one differing live mod-4 sign at depth 1, offset 4.

Let l=lcm(M,30030), t=l−8 and H=32l. Use the following two half-gap words:
```
A=(10,11+t,13+2t,10+t,16+2t,9+t)
B=(10,11+t,13+2t,10+t,16+2t,25+3t).
```
The rows of first differences are (1,2,3,6,7)+t and (1,2,3,6,9)+t, respectively. Thus after taking the second row of differences they are precisely the old mod-32 witness rows, (1,1,3,1) and (1,1,3,3). The next rows are (0,2,2) and (0,2,0), so both are capped by two at depth three; the apices are 2 and 0. At depth one only the last signed comparison changes sign; since t is even it is odd on both sides. Directly at depth two, the changed comparison is −1 versus −3, with the same sign; at depth three it is 2 versus 0; at depth four both relevant differing magnitudes are even. Hence no further live mod-4 sign changes. The same half-gap offset changes by 2l in the raw word, making the final prime offset differ by 4l. Put window A at start x and window B at start x+H; H and 4l both vanish modulo M.

To get a simultaneous prime tuple, build its 14 offsets by accumulating twice the half-gaps on each window, including offsets 0 and H. The last offsets within the respective windows are 14l+26 and 18l+26, so the windows are disjoint. At each small prime dividing 30030 the two seven-site patterns coincide modulo that prime since H and 4l are multiples of it. Modulo 2 the residue set is {0}; modulo 3,5,7 it is {0,2}, {0,1,4}, {0,3,5,6} respectively (substitute t=−8). At 11 and 13 there are at most seven occupied residues. For every larger prime there are at most 14, fewer than the prime. Thus the full offset set misses at least one residue class at every prime.

Primality of the chosen sites alone would not guarantee consecutive windows. For every other *even* offset u interior to either window choose a different prime guard g_u greater than H+18l+26 and impose x≡−u (mod g_u). The guards do not divide any chosen site, because no different offset in this span has the same residue modulo a guard. Add x odd; other odd offsets then yield even composite numbers. These conditions combine to a progression x=x0+Pn. For primes dividing P the selected forms never hit zero; for primes not dividing P, the just-proved admissibility of the offset tuple persists because P is invertible. Dickson for these 14 linear forms completes simultaneous primality for arbitrarily large n. At those n all the guarded interior candidates really are composite. This establishes the stated *conditional* result without asserting the form of any actual high-modulus prime window.

## Compact exact replay of the actual-prime and shape facts

```js
const witness=[
 [6742493,6742507,6742517,6742553,6742559,6742577,6742643],
 [16548317,16548331,16548341,16548377,16548383,16548401,16548403]
];
function prime(x){if(x<2)return false;for(let d=2;d*d<=x;d++)if(x%d===0)return false;return true;}
function chart(a,capDepth){
 let x=a.slice(), live=[];
 for(let d=1;d<=5;d++){
  const z=x.slice(1).map((v,i)=>x[i]-v);
  for(let j=0;j<z.length;j++)if((j&(5-d))===j)live.push([d,j,Number(z[j]<0&&z[j]%2!==0)]);
  x=z.map(Math.abs);
  if(d===capDepth&&!x.every(v=>v===0||v===2))throw Error("cap");
 }
 return [x[0],live];
}
function check(v,result,mark){
 if(String(v.map(x=>x[0]))!==result)throw Error("apex");
 if(String(v[0][1].filter((x,i)=>x[2]!==v[1][1][i][2]).map(x=>x.slice(0,2)))!==mark)throw Error("sign");
}
for(const w of witness){
 const got=[];for(let n=w[0];n<=w.at(-1);n++)if(prime(n))got.push(n);
 if(String(got)!==String(w))throw Error("consecutive");
}
if(witness[0].some((v,i)=>v%64!==witness[1][i]%64))throw Error("mod64");
check(witness.map(w=>chart(w.slice(1).map((v,i)=>(v-w[i])/2),4)),"0,2","3,2");
for(const l of [30030,60060,300300,960960]){
 const t=l-8,a=[10,11+t,13+2*t,10+t,16+2*t,9+t],b=[...a.slice(0,-1),25+3*t];
 check([chart(a,3),chart(b,3)],"2,0","1,4");
}
```
