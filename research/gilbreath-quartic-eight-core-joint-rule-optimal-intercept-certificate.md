# Eight intercepts are necessary and sufficient to certify the quartic joint alias rule

[Kaczynski's joint eight-core rule](https://github.com/eliottcassidy2000/math/blob/deb4b6d11e381fd53c96c1d680450f42717969fa/research/gilbreath-quartic-eight-core-four-conflict-alias-switch.md) is a universal statement over 2,145 intercepts. Its sixteen marking variables have exactly twelve minimal forbidden sets: eight owner/offset clashes and four opposite-offset clashes. This note asks for a smallest set of intercept probes that certifies the *same entire downset*, not merely whether one named palette works.

**Exact result:** eight probes suffice, for example
```
86, 88, 92, 94, 146, 148, 152, 154   (mod 2145).
```
Fewer are impossible. There are exactly 15^8 unordered minimum probe banks modulo 2145.

## The 12-bit obstruction signature

At a fixed intercept b assign a bit to each minimal forbidden pair when no jointly covering shift can accommodate it. Use bits 0–7 for the owner clashing with its own offset in order (0,2,6,8,30,32,36,38). Use bits 8–11 for opposite-offset clashes in order (60,−30),(62,−28),(66,−24),(68,−22). A shift covers a pair only if it covers both named marks together and passes the quartic root test at every wheel prime.

Scan all b modulo 2145 against the 224 shifts covering the unmarked core, in the full shift modulus 15015. The resulting signature histogram is below in hexadecimal, with one representative per signature.

```
mask | count | least intercept
000 | 1573 | 0
200 | 113 | 2
100 | 113 | 4
800 | 113 | 11
400 | 113 | 13
808 | 15 | 86
404 | 15 | 88
202 | 15 | 92
101 | 15 | 94
880 | 15 | 146
440 | 15 | 148
220 | 15 | 152
110 | 15 | 154
```

Every signature rejects at most one owner clash. For each of the eight owner clashes exactly fifteen intercepts reject it, and each of those also rejects the opposite-offset clash involving its own offset. Thus every probe bank must include one residue from each of eight disjoint 15-element classes. Any such choice also rejects all four remaining opposite pairs, proving both the optimum and the count. No admissible marking can be lost by restricting to these probes, because a globally admissible marking works at every intercept. Conversely every globally inadmissible marking contains one minimal forbidden pair: one of the probes rejects the pair and therefore rejects all its supersets. This is an exact set-cover certificate for the wheel rules, not a claim about prime checkpoints or about other offsets.

## Replay

```js
const result=(()=>{
const D=[0,2,6,8,30,32,36,38],N=[60,62,66,68,-30,-28,-24,-22],P=[3,5,7,11,13],mod=(a,p)=>(a%p+p)%p;
const masks=Array.from({length:8},(_,i)=>(1<<i)|(1<<(8+i)));
for(let i=0;i<4;i++)masks.push(1<<(8+i)|1<<(12+i));
const V=P.map(p=>new Set(Array.from({length:p},(_,j)=>(j**4+3*j)%p)));
const good=[];
for(let s=0;s<15015;s++)if(D.every(d=>P.some(p=>(s+d)%p===0))){
 let I=0;for(let i=0;i<8;i++){
  if(P.slice(0,4).some(p=>(s+D[i])%p===0))I|=1<<i;
  if(P.some(p=>(s+N[i])%p===0))I|=1<<(8+i);
 }good.push([s,I]);
}
const seen=new Map();
for(let b=0;b<2145;b++){
 let m=4095;
 for(const [s,I] of good)if(P.every((p,i)=>V[i].has(mod(s-b,p))))masks.forEach((x,i)=>{if((I&x)===x)m&=~(1<<i)});
 if(!seen.has(m))seen.set(m,[]);
 seen.get(m).push(b);
}
const dp=Array(4096);dp[0]=[];
for(const [m,L] of seen)for(let s=0;s<4096;s++)if(dp[s]){
 const z=s|m;if(!dp[z]||dp[z].length>dp[s].length+1)dp[z]=[...dp[s],L[0]];
}
return {sample:dp[4095],masks:[...seen].map(([k,v])=>[k,v.length,v[0]]),good:good.length};
})();
if(result.good!==224 || result.sample.join()!=="86,88,92,94,146,148,152,154" ||
   result.masks.filter(([b,n])=>(b&255)!==0 && n===15).length!==8 ||
   result.masks.some(([b])=>((b&255)&((b&255)-1))!==0))throw Error("intercept certificate");
console.log(result);
```
