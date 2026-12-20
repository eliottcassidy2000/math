# Sharp saturated two-spike height fence for cap-ten Gilbreath windows

An all-wheel admissible 224-gap word with exactly two ordinary gaps above 10 must have one ordinary gap at least **116,046,353,300,041,946**. Exactly two words attain the bound, reversals of each other. Their depth-223 normalized apex is **4,859,214,798,843,176**. This saturated profile cannot occur on consecutive primes starting at or below **1.99 × 10^23**.

[Shannon's cap-ten ceiling](https://github.com/eliottcassidy2000/math/blob/070b74a9b88a2d5bc195c3593514204e924add2a/research/shannon-gilbreath-exact-cap-ten-run-74-and-spike-density.md) forces three 74-gap arms, each one of six extremizers and each of half-span 225. This extends [Euclid's one-spike minimum](https://github.com/eliottcassidy2000/math/blob/ee4075479bade723470fe85714ed9a4df60210a6/research/euclid-gilbreath-longest-one-spike-minimum-height-splice.md), and complements [Hadamard's sharp hiding depths](https://github.com/eliottcassidy2000/math/blob/cd99276cb2b9d869407232088f2a0b189f8e6f1a/research/hadamard-gilbreath-sharp-hidden-two-and-three-spike-depths.md).

Write A,B,C for the arm half-offset sets and X,Y≥231 for consecutive arm-start shifts. Minimize max(X,Y); the exceptional ordinary gaps are 2(X−225), 2(Y−225). At each odd prime p≤223 require the full union A ∪ (X+B) ∪ (X+Y+C) to omit a residue. Subsequent primes exceed the 225 marks, and 2 is automatic in ordinary offsets. Each adjacent pair must first pass its projected wheel. For each ordered arm pair combine singleton shift congruences by CRT, then filter by the other primes. Join surviving legs only at the same named middle arm and test the full union. The pairwise tests do not replace this final test. The witness at 58,023,176,650,021,198 bounds the square needed for exhaustive minimization; 13,731 CRT representatives reduce to 126 legs and 2,598 joined candidates. Both winners are given in the replay.

The early-prime replay shows no starting prime ≤225 supplies the first 74-gap cap-ten arm. Larger starts force admissibility by omitting zero at each prime tested. By [Axler's Theorem 4.1](https://arxiv.org/pdf/1703.08032#page=10), when 6,034,256≤x≤2×10^23 the next prime gap is at most 0.087x/log^3(x), an increasing upper bound in this range and below 1.156×10^17 using log(2×10^23)>53.2. Bertrand covers smaller x. If the first prime is ≤1.99×10^23, the first spike starts at most 450 later. With its gap at most 1.156×10^17, the second spike still starts below 2×10^23 after the middle arm (another 450). Hence both gaps are too small. This excludes only the saturated two-spike window in the stated range; shorter windows and the prime-2 wall remain open.

## Exact JavaScript replay

```js
const base=["32432123454234512435343533421215151354323342454321245334353454515121231321","32451234542345124353435334212151513542123342454321245334353454515121231321","32432123454234512435343533421215154542123342454321245334353454515121231321"];
const W=base.concat(base.map(s=>[...s].reverse().join("")));
const S=W.map(w=>[...w].reduce((a,c)=>[...a,a.at(-1)+Number(c)],[0]));
const prime=n=>{for(let q=2;q*q<=n;q++)if(n%q===0)return false;return n>=2;};
const P=Array.from({length:223},(_,i)=>i+3).filter(prime);
const C=P.map(p=>({b:BigInt(p),full:(1n<<BigInt(p))-1n,A:S.map(s=>Array.from({length:p},(_,x)=>s.reduce((m,y)=>m|1n<<BigInt((y+x)%p),0n)))}));
const L=Array.from({length:6},()=>Array.from({length:6},()=>[]));
const cap=58023176650021198n;let raw=0,legs=0,pairs=0,best=cap+1n, wins=[];
for(let i=0;i<6;i++)for(let j=0;j<6;j++){
 let a=0n,m=1n,T=[];
 for(const {b,A,full} of C){const ok=A[j].map(v=>(A[i][0]|v)!==full);if(ok.filter(Boolean).length===1){let r=BigInt(ok.indexOf(true));while(a%b!==r)a+=m;m*=b;}else T.push([b,ok]);}
 for(let x=a<231n?a+m:a;x<=cap;x+=m){if(x<231n)throw Error("CRT stride");raw++;if(T.every(([b,ok])=>ok[Number(x%b)])){L[i][j].push(x);legs++;}}
}
for(let i=0;i<6;i++)for(let j=0;j<6;j++)for(let k=0;k<6;k++)for(let x of L[i][j])for(let y of L[j][k]){
 let r=x>y?x:y;if(r>best)continue;pairs++;
 if(!C.every(({b,A,full})=>(A[i][0]|A[j][Number(x%b)]|A[k][Number((x+y)%b)])!==full))continue;
 if(r<best){best=r;wins=[]}wins.push([i,j,k,String(x),String(y)]);
 let row=[...[...W[i]].map(BigInt),x-225n,...[...W[j]].map(BigInt),y-225n,...[...W[k]].map(BigInt)];
 for(let t=row.length-1;t;t--)for(let a=0;a<t;a++){let u=row[a]-row[a+1];row[a]=u<0n?-u:u;}
 if(r===cap&&row[0]!==4859214798843176n)throw Error("apex");
}
if(best!==cap||raw!==13731||legs!==126||pairs!==2598||String(wins)!=="0,4,1,708856999402937,58023176650021198,4,1,3,58023176650021198,708856999402937")throw Error("result");
const ps=Array.from({length:998},(_,i)=>i+2).filter(prime);
for(let i=0;ps[i]<=225;i++){let j=i;while(ps[j+1]-ps[j]<=10)j++;if(j-i>=74)throw Error("early prime arm");}
if(87n*(2n*10n**23n)*10n**3n>=1000n*532n**3n*115600000000000000n)throw Error("short interval");
```
