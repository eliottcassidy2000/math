# The actual span-168 first-drop pair extends to a sharply priced swap family

Start from the [actual span-168 witness](https://github.com/eliottcassidy2000/math/blob/021896c80cca6ccf10a8ad18c333d1244458c576/research/weil-gilbreath-actual-first-drop-pairs-minimum-through-100-million.md) whose half-gap words are (1,2,22,6,8) and (1,2,6,22,8). Replace the middle pair by c+q,c in one order and c,c+q in the other, where q=2^s, s>=4, and c=4,5,6,7. For all these values the two full 15-cell dyadic valuation profiles coincide and the first strict drops are positive at depths 3 and 4.

The first two fold rows for A, B are respectively
    A: [1,c+q−2,q,8−c], [c+q−3,c−2,q+c−8];
    B: [1,c−2,q,c+q−8], [c−3,q−c+2,8−c].
The last rows are A:[q−1,q−6],[5] and B:[q−2c+5,q−6],[|2c−11|]. The paired entries below depth two are odd where they differ; above that, each variable pair differs by adding a multiple of q and possibly negating, with nonzero absolute representative below q. Thus the full valuation check includes zeros and is exact. The gap change is exactly q, so the maximal preserved precision is exactly s, not s+1.

## Minimum span inside this scaffold

Place the two nonoverlapping six-site supports in either order, with a positive half-gap g between the two window endpoints. Each has half-span q+2c+11. There are 12 required prime sites. To be admissible it suffices to check odd primes 3,5,7,11: 2 is automatic, and no prime >=13 can be exhausted by 12 sites. For each c, order, and p find the g residues on which the union misses a residue at p. Then enumerate 1<=g<=1155=3*5*7*11, which is exhaustive for all possible bridge choices. The exact minimum total span in ordinary integer coordinates is four times q plus twice the following additive half-span:

|s condition|additive half-span|Existence|
|--|--:|--|
|s = 1 mod 4|44|yes|
|s = 0 mod 4|52|yes|
|s = 2 mod 4|—|no; every c hits a complete wheel already in one window|
|s = 7 mod 12|65|yes|
|s = 3 mod 4, s ≠ 7 mod 12|59|yes|

This is an exhaustive minimum *inside the specified swap family*, not the minimum over all admissible tapes. Powers of 2 modulo the four odd primes have joint period 60; checking s=4,...,63 proves the table without asymptotics.

At s=4 the optimal c=6, g=6, and either order works. In the actual witness order, the required half-offsets are 0,1,3,25,31,39,45,46,48,54,76,84. Of the two allowed start phases on the 3·5·7·11 wheel, both leave exactly the bridge half-offsets 1 and 4 alive (relative to 39). Adding 13 leaves six joint start phases: four keep both half-offsets and two keep only 1. The real start 69074561 is 5561 modulo 15015; trial division on the full interval finds that the half-offset 4 supplies the actual intervening prime and half-offset 1 is composite. The wheel permits a site but never forces it to be prime.

## Exact enumeration

```js
const ps=[3,5,7,11], mod=(a,p)=>(a%p+p)%p;
const pref=w=>w.reduce((a,x)=>[...a,a.at(-1)+x],[0]);
for(let s=4;s<64;s++){
 let best=Infinity;
 for(let c=4;c<=7;c++)for(let flip=0;flip<2;flip++){
  const G=ps.map(p=>{
   const q=Number((1n<<BigInt(s))%BigInt(p));
   let A=pref([1,2,c+q,c,8]),B=pref([1,2,c,c+q,8]);
   if(flip)[A,B]=[B,A];
   return Array.from({length:p},(_,g)=>g).filter(g=>
     new Set([...A,...B.map(x=>x+A.at(-1)+g)].map(x=>mod(x,p))).size<p);
  });
  for(let g=1;g<=1155;g++)if(ps.every((p,i)=>G[i].includes(g%p))){
   best=Math.min(best,4*c+22+g); break;
  }
 }
 const expect=s%4===0?52:s%4===1?44:s%4===2?Infinity:s%12===7?65:59;
 if(best!==expect)throw Error([s,best,expect]);
}
```

The support remains interior, so neither first-drop timing nor these modular minima address the leading prime-2 column.
