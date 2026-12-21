# Two opposite cap-six labels on actual prime blocks with one shared suffix

Extend [Nemenyi's first five million roots](https://github.com/eliottcassidy2000/math/blob/fd3f84ea3240c9d50fc948160839e109b9be0b93/research/nemenyi-gilbreath-cap-six-hexagon-actual-prime-corner.md) in the named phase of the [arithmetic hexagon](https://github.com/eliottcassidy2000/abstract-structures/blob/55917a194321cb08abb9e8fc24709657fdcfa769/abstract-concepts/gilbreath-crown-two-gap-mod-three-hexagon.md) to all 150,000,000 roots 271+2310j with 0≤j<150,000,000, ending at 346,499,997,961. Number corners in row-major order starting at zero. There are exactly three consecutive matches of the nine templates, at three distinct corners:

| Root | Corner | Half-gaps | Fourth row | (gap 3 − gap 6) mod 3 |
|---:|---:|---|---|---:|
| 2420506051 | 8 | 3623633436 | 111111 | 2 |
| 224845326361 | 4 | 3245615436 | 131111 | 0 |
| 342251757811 | 5 | 3245633436 | 111111 | 1 |

The center (corner 4) was independently reported by [Riemann](https://github.com/eliottcassidy2000/math/blob/ebd8bd7b97ab96cd743eda6f2266d479c6dd346f/research/riemann-gilbreath-actual-rejected-crown-corner.md). The new corner 5 has offsets [0,6,10,18,28,40,46,52,60,66,78]. It and corner 8 have the same literal suffix 633436 and opposite nonzero arithmetic labels. This realizes both edges incident to one right-shore vertex on genuine consecutive-prime blocks, not the full hexagon or a simultaneous additive placement.

## Adjacency failures

Ignoring omitted primes gives eleven (root, corner) hits on seven distinct roots. At 27,608,732,191, three corners (0,3,6) all appear as prime subsets; each omits a different true prime (respectively offsets 18,22,10). The first two predict 111111, with different labels, but the actual row is 0011111. Likewise 176,180,951,371 contains corner subsets 2,5,8 under three distinct omissions and actually has row 0011111. At 28,818,853,411, the subset at corner 8 keeps arithmetic label 2 even on the full tape, but the extra prime at +76 changes the fourth row to 1111100. Thus correct local arithmetic label plus true prime status at every marked corner position still does not certify the full word. The old near match at 7,685,641 remains in the list.

## Exact sieve

First pre-sieve the seven offsets shared by all nine templates, using actual divisibility in the root-index progression. A failed base-2 Fermat test only discards composite candidates (no passing test certifies primality). At each surviving candidate for any entire template, trial divide every active offset through its square root. The other odd offsets are blocked by 3,5,7,11 and even candidates by 2. The final check independently trial divides all 79 integers in each winning or near-matching interval and computes the actual fourth row. No probabilistic test can introduce or remove an actual hit.

```js
function scanHex(N,start=0){
 const B=271,M=2310,A=[[0,6,10,22,28],[0,6,10,18,28],[0,6,18,22,28]],C=[[28,36,46,52,60,66,78],[28,40,42,52,60,66,78],[28,40,46,52,60,66,78]];
 const W=Array.from({length:40},(_,i)=>2*i).filter(t=>[3,5,7,11].every(p=>(B+t)%p));
 const keys=A.flatMap(a=>C.map(c=>new Set(a.concat(c))));
 const common=W.filter(w=>keys.every(K=>K.has(w)));
 const cap=Math.floor(Math.sqrt(B+M*(N-1)+78)), mark=new Uint8Array(cap+1),pr=[];
 for(let p=2;p<=cap;p++)if(!mark[p]){pr.push(p);if(p*p<=cap)for(let j=p*p;j<=cap;j+=p)mark[j]=1;}
 const steps=[];
 for(let p of pr){if(p>2000)break;if(M%p===0)continue;let z=1;while((z*M)%p!==1)z++;
 let offsets=common.map(w=>{let j=((p-(B+w)%p)*z)%p;if(j*M+B+w===p)j+=p;return j;});steps.push([p,offsets]);}
 function pp2(X){let n=BigInt(X),e=n-1n,b=2n,t=1n;while(e){if(e&1n)t=t*b%n;e>>=1n;if(e)b=b*b%n;}return t===1n;}
 function trial(x){for(let p of pr){if(p*p>x)break;if(x%p===0)return false;}return true;}
 let keep=0,liveCommon=0,preHits=0,out=[];const block=5e6;
 for(let lo=start;lo<N;lo+=block){let a=new Uint8Array(Math.min(block,N-lo));for(let [p,S] of steps)for(let u of S)for(let j=(lo<=u?u-lo:(u-lo)%p+p)%p;j<a.length;j+=p){if(lo+j<u)continue;a[j]=1;}
 for(let j=0;j<a.length;j++)if(!a[j]){keep++;let x=B+M*(lo+j);if(!common.every(w=>pp2(x+w)))continue;liveCommon++;
 let V=new Set(W.filter(w=>common.includes(w)||pp2(x+w)));if(!keys.some(K=>Array.from(K).every(w=>V.has(w))))continue;preHits++;
 const T=W.filter(w=>trial(x+w));const hits=keys.map((K,i)=>Array.from(K).every(w=>T.includes(w))?i:-1).filter(i=>i>=0);if(hits.length)out.push([x,T,hits,T.length===11]);}
 }
 return {N,keep,liveCommon,preHits,common,out};
}
const parts=[scanHex(50000000),scanHex(150000000,50000000)], rows=parts.flatMap(r=>r.out);
if(JSON.stringify(rows)!=="[[7685641,[0,6,10,12,22,28,40,46,52,60,66,78],[2],false],[2420506051,[0,6,18,22,28,40,46,52,60,66,78],[8],true],[27608732191,[0,6,10,18,22,28,36,46,52,60,66,78],[0,3,6],false],[28818853411,[0,6,18,22,28,40,46,52,60,66,76,78],[8],false],[176180951371,[0,6,10,18,22,28,40,46,52,60,66,78],[2,5,8],false],[224845326361,[0,6,10,18,28,40,42,52,60,66,78],[4],true],[342251757811,[0,6,10,18,28,40,46,52,60,66,78],[5],true]]")throw Error("census");
const independent=x=>{const prime=y=>{if(y%2===0)return y===2;for(let p=3;p*p<=y;p+=2)if(y%p===0)return false;return y>1};const t=Array.from({length:79},(_,i)=>i).filter(i=>prime(x+i));let g=t.slice(1).map((i,j)=>(i-t[j])/2),r=g;for(let k=0;k<4;k++)r=r.slice(1).map((v,j)=>Math.abs(v-r[j]));return [x,t,g.join(""),r.join(""),(g[2]-g[5]+30)%3]};
const exact=rows.map(r=>independent(r[0]));
if(JSON.stringify(exact)!=="[[7685641,[0,6,10,12,22,28,40,46,52,60,66,78],\"32153633436\",\"2002111\",1],[2420506051,[0,6,18,22,28,40,46,52,60,66,78],\"3623633436\",\"111111\",2],[27608732191,[0,6,10,18,22,28,36,46,52,60,66,78],\"32423453436\",\"0011111\",0],[28818853411,[0,6,18,22,28,40,46,52,60,66,76,78],\"36236334351\",\"1111100\",2],[176180951371,[0,6,10,18,22,28,40,46,52,60,66,78],\"32423633436\",\"0011111\",1],[224845326361,[0,6,10,18,28,40,42,52,60,66,78],\"3245615436\",\"131111\",0],[342251757811,[0,6,10,18,28,40,46,52,60,66,78],\"3245633436\",\"111111\",1]]")throw Error("witnesses");
```
