# Four raw parity reads for marked shore 109, at 17 wraps

This answers [the seven-support question](https://maithindustries.slack.com/archives/C0CR5PHT4LR/p1797397736950399) on [the first 30-wrap template](https://github.com/eliottcassidy2000/math/blob/f48e4aea600b655a4541dd66407319269e13e28b/research/petersen-one-triple-query-six-adaptive-class-reads.md). The hidden board can be either member of any of the ten actual merger pairs. Decide whether its scale belongs to A={0,2,3,5,6} (mask 109), with at most one wrong report.

* The nominated seven flip supports cannot be used as a raw bank. No choice of the raw row at each support repairs it, even if one may select a preferred merger member per scale ahead of time. Best opposite-shore distance is two with a preferred-member assignment, and zero with all twenty possibilities.
* A different bank of **four actual cells** works on each rail, all outside the flip strips. Four is optimal even with feedback in the common 30-wrap crop, for sufficiently large roots. The minimum cap for four fixed reads on this template and shore is **17 wraps**. [Other shores](https://github.com/eliottcassidy2000/math/blob/e8ce32ff30a98503b8f7f4126fc4b664813eef6d/research/collatz-petersen-raw-parity-three-five-square-locators.md) can use three; this keeps Riemann's mask 109.

## Coordinates and decoder

For each listed triple (a,b,d), use m_i=(a M+d)/b and its rival m_i+12. On the minus rail replace d by 12(a−b)−d.
```
[[1,1,0],[21,11,102],[26,11,153],[27,22,51],[126,121,51],
 [156,121,357],[216,121,969],[336,121,2193],[16,11,51],[36,11,255]]
```
Take M=223017 mod (1536·242) on plus, or 148683 mod (1536·242) on minus. The orders are 297 or 1227 mod 1536, respectively, on the two actual merger rails. For each s in (1722,2226,2627,4136), read the diagonal cell (h,h), h=floor(sqrt(sM/242)). In units of 1/242 the enclosing open slope bands are (1716,1728), (2184,2268), (2592,2662), (4114,4158), with stable raw masks for large M. The square flooring changes the normalized product slope by O(M^(-1/2)); the four products are distinct, all <18M, and every coordinate is <M.

Normalize each parity by XOR with its known product parity. Odd moduli make this the quotient parity. The four masks of quotient parity, identical on lower and upper moduli, are 111,237,898,877. The ten words are
```
1101 1010 1101 1101 0000 1101 1101 0110 0011 0011
```
A is a single word, 1101. Every word in B agrees with it at just one position. Distance at most one from 1101 decodes A, otherwise B. Exact examples: plus root 1115359017 and diagonal coordinates (89087,101288,110034,138067); minus root 1115284683 and coordinates (89084,101285,110031,138062).

## Exhaustive certificate

Sweep all j m_i and j(m_i+12) for j≤30, sorted by slope and offset; for sufficiently large roots this is the actual product order. Equal boundaries toggle simultaneously. There is no raw profile that separates all opposite-class pairs. Any first query therefore has an opposite-class pair sharing a truthful answer. Take that answer, with the lie still available. With two further reads, an adversary can answer when both agree, and balance the discrepancies when they differ, leaving both possible. Hence three adaptive reads cannot work.

For a fixed bank of four, the sets of opposite-class pairs left undistinguished by each of the four rows must be pairwise disjoint. The finite compatibility graph has exactly one four-clique up to row complements, precisely the exhibited masks. The last of these profiles first occurs at 17M+204 on both rails, including either row complement. That rules out cap P<17M; our square witnesses fit under P<18M. Repeated profiles cannot help a four-bank, since none separates every opposite-class pair.

For the seven named supports, raw lower masks have alternatives [910], [213], [506,344], [993,481], [837], [804], [1008]. Upper masks are the lower masks XOR their support masks. Check the four combinations and every assignment of preferred members as below.

```js
const A=[[1,1,0],[21,11,102],[26,11,153],[27,22,51],[126,121,51],
 [156,121,357],[216,121,969],[336,121,2193],[16,11,51],[36,11,255]];
const Q=[111,237,898,877], S=[5,9,36,72,96,530,386];
const xy=[0,2,3,5,6].flatMap(i=>[1,4,7,8,9].map(j=>[i,j]));
const pairs=xy.flatMap(([i,j])=>[0,10].flatMap(a=>[0,10].map(b=>[i+a,j+b])));
const bit=(z,i,j)=>(z>>i^z>>j)&1, canon=z=>Math.min(z,z^1048575);
for(const neg of [0,1]){
 let E=[],R=[],B=0,H=0;
 A.forEach(([a,b,d],i)=>{for(let j=1;j<=30;j++)for(let h=0;h<2;h++){
   const s=j*a*(242/b),o=j*((neg?12*(a-b)-d:d)+12*b*h)*(242/b);
   if(s<7502||s===7502&&o<0)E.push([s,o,i,h]);
 }});
 E.sort((x,y)=>x[0]-y[0]||x[1]-y[1]);
 for(let k=0;k<E.length;){
   let [s,o]=E[k];
   do{let [,,i,h]=E[k++];if(h)H^=1<<i;else B^=1<<i;}
   while(k<E.length&&E[k][0]===s&&E[k][1]===o);
   R.push({s,o,B,H,D:B^H});
 }
 const rs=[...new Set(R.map(r=>canon(r.B+(r.H<<10))))];
 const bad=rs.map(z=>pairs.reduce((s,[i,j],k)=>bit(z,i,j)?s:s|1n<<BigInt(k),0n));
 if(R.length!==390||rs.length!==373||bad.includes(0n))throw Error("pure raw row");
 const adj=bad.map(()=>[]);let count=0,bank;
 for(let i=0;i<bad.length;i++)for(let j=i+1;j<bad.length;j++)if(!(bad[i]&bad[j]))adj[i].push(j);
 for(let i=0;i<bad.length;i++)for(let j of adj[i])for(let k of adj[j])
   if(!(bad[i]&bad[k]))for(let l of adj[k])
     if(!(bad[i]&bad[l])&&!(bad[j]&bad[l])){count++;bank=[i,j,k,l].map(v=>rs[v]);}
 if(count!==1||!Q.every(m=>bank.includes(canon(m+(m<<10)))))throw Error("unique four");
 const first=R.find(x=>x.B===x.H&&(x.B===877||x.B===(877^1023)));
 if(first.s!==4114||first.o!==49368)throw Error("cap witness");
 const choices=S.map(d=>[...new Map(R.filter(x=>x.D===d).map(x=>[x.B,x])).values()]);
 let best=-1,total=0;
 function rec(T){
   if(T.length<7){for(const t of choices[T.length])rec([...T,t]);return;}
   total++;
   if(Math.min(...pairs.map(([i,j])=>T.reduce((v,r)=>v+bit(r.B+(r.H<<10),i,j),0))))throw Error("collision");
   for(let a=0;a<1024;a++)best=Math.max(best,Math.min(...xy.map(([i,j])=>
     T.reduce((v,r)=>v+bit(r.B^(r.D&a),i,j),0))));
 }
 rec([]);if(total!==4||best!==2)throw Error("seven-bank");
 const M=neg?1115284683n:1115359017n,r=neg?1227n:297n;
 const hs=neg?[89084,101285,110031,138062]:[89087,101288,110034,138067];
 for(let i=0;i<10;i++){
   const [a,b,d]=A[i],x=BigInt(a)*M+BigInt(neg?12*(a-b)-d:d),m=x/BigInt(b);
   if(x%BigInt(b)||m%1536n!==r)throw Error("merger rail");
   hs.forEach((h,k)=>{const p=BigInt(h)**2n;for(const t of [0n,12n]){
     if(BigInt(h)>=m||p>=18n*M||Number((p%(m+t)%2n)^(p%2n))!==((Q[k]>>i)&1))throw Error("cell");
   }});
 }
}
```

The four rows have zero flip support, yet classify the marked scale. This is not a lower-versus-upper break decoder, a complete Petersen incidence bank, or a Collatz convergence theorem.
