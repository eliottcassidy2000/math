# The 41 and 641 zeros share one page on the 88-step rival

On the original arm of the [three-clock square chord at k=17](https://github.com/eliottcassidy2000/abstract-structures/blob/ae68cfbd5b254a0f81887edcf21efb852519a7d9/concepts/guarded-computation/collatz-two-rail-square-sum-chord-cap-and-88-receipt.md), [41 and 641 cannot mark the same page through the second spill](https://github.com/eliottcassidy2000/math/blob/b568c69a14ffd43078ff7886d73869cff45ebee7/research/littlewood-collatz-641-opens-between-chord-blocks.md). That separation is **not** a property of the entire receipt. The other arm, using the same exact 88-step word, has one common page. The common page can be lifted to arbitrary powers of both primes if the initial 41 mark need only remain modulo 41. Keeping that initial mark modulo 41² gives an exact veto.

Retain the published family m=Ct², C=1993757677207169, and t=t0 mod P with t0=183073294664329, P=1613425798737126. This keeps the chord, the three initial marks on the original arm, and the smaller-source certificate. Table order here is 4x+1. Trace backwards from the first spill along the given reverse word, and number the spill 0, the fresh source 88.

- The **only** rival page divisible by 41 is at reverse depth **30**, or forward step **58** from the rival's seed.
- At that page the 641 mark occurs iff t≡±93 mod 641. Both roots are simple. For instance t=829483933845547093 satisfies the original progression and gives a genuine smaller source and table order divisible by 41·641 at this page.
- Among all rival pages there are 48 where a 641 mark is possible for some t. One t can give at most two such marks on the rival, and t≡±93 gives only the depth-30 mark.
- Modulo 41² within t≡3 mod41, the original initial page needs t≡1151; the rival's depth-30 page needs t≡44. The classes differ. Thus if the initial 41 mark is held at precision two or more, the rival contact has exactly one factor 41. If it is held only at precision one, the rival root is simple at 41 (its lift mod41² is 44) and the 641 root 93 lifts to 33425 mod641². Independent CRT lifts give arbitrarily deep simultaneous contacts *on this same rival page* without changing the word, the chord or the other initial marks.

## Exact ledger

For fixed reverse bits, every intermediate table order is affine in m in the ring localized at 2 and 3, hence of the form A t²+B mod any prime power used here. The leading coefficient is a unit at 41 and 641 (C and the linear word gains are units). The following finite replay checks all root possibilities, proves uniqueness of the rival's 41 page, and verifies the physical smaller-source witness. Equality of the two clock readings is an address property on the rival, not a second shared orbit vertex.

```js
const w="1000100010110100011100110010001010111100110101101001001010111111111111111111111111111111";
const C=1993757677207169n,t0=183073294664329n,P=1613425798737126n;
const mod=(x,p)=>(x%p+p)%p;
function rows(t,p){
 const i2=(p+1n)/2n,i3=p%3n===1n?(2n*p+1n)/3n:(p+1n)/3n;
 let z=mod((9n**17n*C*t*t-5n)*i2,p),a=[z];
 for(const b of w){z=mod(b==="1"?(2n*z-1n)*i3:2n*z,p);a.push(z);}
 return a.flatMap((x,j)=>mod(4n*x+1n,p)===0n?[j]:[]);
}
const eq=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
if(w.length!==88||!eq(rows(t0,41n),[30]))throw Error("41");
let poss=new Set(),largest=0,rr=[];
for(let a=0n;a<641n;a++){
 const hits=rows(a,641n);for(const j of hits)poss.add(j);
 largest=Math.max(largest,hits.length);
 if(hits.includes(30))rr.push(Number(a));
}
if(poss.size!==48||largest!==2||!eq(rr,[93,548])||!eq(rows(93n,641n),[30]))throw Error("641");
let o=[],r=[],l=[];
for(let j=0n;j<41n;j++){
 const t=3n+41n*j;
 if(mod(4n*(8n**17n*C*t*t-5n)+1n,1681n)===0n)o.push(Number(t));
 if(rows(t,1681n).includes(30))r.push(Number(t));
}
for(let j=0n;j<641n;j++){const t=93n+641n*j;if(rows(t,410881n).includes(30))l.push(Number(t));}
if(!eq(o,[1151])||!eq(r,[44])||!eq(l,[33425]))throw Error("lifts");
const t=829483933845547093n,m=C*t*t,n=8n**17n*m-5n,z=(9n**17n*m-5n)/2n;
if(mod(t-t0,P)!==0n)throw Error("prior progression");
let a=z;
for(let i=0;i<88;i++){
 const b=w[i];if(b==="1"&&(2n*a-1n)%3n!==0n)throw Error("guard");
 a=b==="1"?(2n*a-1n)/3n:2n*a;
 if(i===29&&mod(4n*a+1n,41n*641n)!==0n)throw Error("physical page");
}
const T=x=>x%2n?(3n*x+1n)/2n:x/2n;
if(a<=0n||a>=n)throw Error("height");
for(let i=0;i<88;i++)a=T(a);
if(a!==z)throw Error("meeting");
```

This extends the named marked receipt rather than supplying a universal Collatz descent rule. The two clock phases cannot coincide on the original arm, but the same real join carries their simultaneous address on the other arm.
