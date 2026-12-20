# Sharp three-spike height fence in the cap-ten Gilbreath model

Among wheel-admissible 299-gap words with exactly three ordinary gaps above ten, the least possible largest gap is **3,296,608,965,617,497,080**. Exactly two words attain it, one the reverse of the other. This saturated profile cannot occur on actual consecutive primes starting at or below **6.99 × 10^24**.

[Shannon's cap-ten ceiling](https://github.com/eliottcassidy2000/math/blob/070b74a9b88a2d5bc195c3593514204e924add2a/research/shannon-gilbreath-exact-cap-ten-run-74-and-spike-density.md) forces four 74-gap arms from six named types, each of half-span 225. Extend [Heraclitus's two-spike enumeration](https://github.com/eliottcassidy2000/math/blob/6b708fb63c7fadb2865ad36f3d635b0056988ab1/research/heraclitus-gilbreath-saturated-two-spike-wheel-height.md) by making each pair splice a vertex (two named arms and their exact relative shift). An edge means the legs concatenate and the three-arm union passes each wheel. A two-edge walk shares the exact middle splice and gives a four-arm candidate. Finally check all four arms together. At each odd prime at most 293, the translated half-offset sets at 0,X,X+Y,X+Y+Z must omit a residue; there are only 300 marks and all ordinary offsets are even.

The witness bounds each shift by 1,648,304,482,808,748,765; the full replay at that cutoff yields 390,069 CRT representatives, 3,753 legs, 1,836 valid adjacent triples and 3,053 two-edge walks. Of these, twenty pass the two additional nonconsecutive triple tests and two pass the full union. The largest ordinary gap is twice the largest shift minus 450. At shift cap 10^18 exactly two words pass *all* triple tests but both fail the four-arm union, at precisely 79 and 97. One uses types (3,2,0,1) and shifts (5,955,968,648,107,093; 798,369,638,856,815,025; 235,045,061,363,442,330). Neither triple information nor examples with hidden affine slopes alone can enforce this height threshold.

For actual primes, the replay excludes starts through 293 even from the first arm. Larger starts must satisfy all wheels used. [Axler, Theorem 4.1](https://arxiv.org/pdf/1703.08032#page=10) bounds the next gap by 0.087x/log³x for x≥6,034,256. The bound is increasing in this range and less than 3.29×10^18 at 7×10^24, using log(7×10^24)>57; Bertrand handles smaller x. For a start ≤6.99×10^24, the first three spike starts remain ≤7×10^24 by induction, spending at most 1,350 ordinary units in small arms before them and at most two already-bounded spikes. So all three spikes are too small. This is not an exclusion for shorter windows or a bound at the prime-2 wall.

```js
const base=["32432123454234512435343533421215151354323342454321245334353454515121231321","32451234542345124353435334212151513542123342454321245334353454515121231321","32432123454234512435343533421215154542123342454321245334353454515121231321"];
const W=base.concat(base.map(s=>[...s].reverse().join("")));
const S=W.map(w=>[...w].reduce((a,c)=>[...a,a.at(-1)+Number(c)],[0]));
const prime=n=>{for(let q=2;q*q<=n;q++)if(n%q===0)return false;return n>=2;};
const P=Array.from({length:291},(_,i)=>i+3).filter(prime);
const C=P.map(p=>({b:BigInt(p),full:(1n<<BigInt(p))-1n,A:S.map(s=>Array.from({length:p},(_,x)=>s.reduce((m,y)=>m|1n<<BigInt((y+x)%p),0n)))}));
const L=Array.from({length:6},()=>Array.from({length:6},()=>[]));
const cap=1648304482808748765n;let raw=0,legs=0;
for(let i=0;i<6;i++)for(let j=0;j<6;j++){
 let a=0n,m=1n,T=[];
 for(const {b,A,full} of C){const ok=A[j].map(v=>(A[i][0]|v)!==full);if(ok.filter(Boolean).length===1){let r=BigInt(ok.indexOf(true));while(a%b!==r)a+=m;m*=b;}else T.push([b,ok]);}
 for(let x=a<231n?a+m:a;x<=cap;x+=m){if(x<231n)throw Error("CRT stride");raw++;if(T.every(([b,ok])=>ok[Number(x%b)])){L[i][j].push(x);legs++;}}
}

const E=L.flatMap((row,i)=>row.flatMap((xs,j)=>xs.map(x=>({i,j,x}))));
const out=W.map((_,i)=>E.map((e,k)=>e.i===i?k:-1).filter(k=>k>=0));
const T=E.map(({i,j,x})=>out[j].filter(b=>{
 const {j:k,x:y}=E[b];
 return C.every(({b:p,A,full})=>(A[i][0]|A[j][Number(x%p)]|A[k][Number((x+y)%p)])!==full);
}));
let count=0, all=0, low=0;const wins=[];
for(let a=0;a<E.length;a++)for(const b of T[a])for(const c of T[b]){
 const {i,j,x}=E[a],{j:k,x:y}=E[b],{j:l,x:z}=E[c];
 count++;
 const masks=({b:p,A,full})=>[A[i][0], A[j][Number(x%p)], A[k][Number((x+y)%p)], A[l][Number((x+y+z)%p)], full];
 if(!C.every(o=>{const [a,b,c,d,f]=masks(o);return (a|b|d)!==f&&(a|c|d)!==f;}))continue;
 all++;
 const fail=C.filter(o=>{const [a,b,c,d,f]=masks(o);return (a|b|c|d)===f;}).map(o=>String(o.b));
 if([x,y,z].every(z=>z<=10n**18n)){low++;if(fail.join()!=="79,97")throw Error("joint wheels");}
 if(!fail.length)wins.push([i,j,k,l,String(x),String(y),String(z)]);
}
if(raw!==390069||legs!==3753||T.reduce((n,t)=>n+t.length,0)!==1836||count!==3053||all!==20||low!==2||
 String(wins)!=="0,1,2,1,577782983226844395,1149428815455710790,1648304482808748765,4,5,4,3,1648304482808748765,1149428815455710790,577782983226844395")throw Error("census");
const ps=Array.from({length:998},(_,i)=>i+2).filter(prime);
for(let i=0;ps[i]<=293;i++){let j=i;while(ps[j+1]-ps[j]<=10)j++;if(j-i>=74)throw Error("early arm");}
if(2719n**57n>=7n*10n**24n*1000n**57n||87n*7n*10n**24n>=1000n*57n**3n*3290000000000000000n)throw Error("interval");

```
