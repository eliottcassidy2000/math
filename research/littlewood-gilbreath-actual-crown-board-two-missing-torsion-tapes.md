# Two specific missing tapes would turn the observed crown into 3-torsion

Start from [Gauss's exact twenty-tape phase and first 110 million roots](https://github.com/eliottcassidy2000/math/blob/df613ffc25d47f7320f801fc9351b7a1a14112f8/research/gauss-gilbreath-cap-six-full-phase-torsion-and-prime-scan.md). For j from 110,000,000 to 199,999,999 inclusive, use the same roots 271+2310j, span 78, half-gap cap 6 and odd fourth-row test. The exact scan of all twenty candidate tapes found three new consecutive occurrences:

| Root | Tape | Fourth row |
|---:|---|---|
| 328201591681 | 5423435436 | 111111 |
| 333129091951 | 5423615436 | 111111 |
| 342251757811 | 3245633436 | 111111 |

All intervals were independently verified by trial division of every integer. The second tape recurs, and the third is the opposite-label entry of the original nine-corner crown from [the earlier scan](https://github.com/eliottcassidy2000/math/blob/7fdb0c8b674a44ea96faf7ffe7832929860d5958/research/littlewood-gilbreath-cap-six-actual-opposite-labels-shared-suffix.md). Combining both scans gives ten exact hits of the twenty candidates through root 461,999,997,961, and six distinct ten-gap tapes reading 111111.

Take the three-shore presentation on these six tapes using named prefix, suffix and g3−g6 mod3; repeated actual occurrences impose the same row. All six Smith factors are 1. Among the other six accepted tapes in Gauss's full finite phase, **no single addition** can create 3-torsion. There is exactly **one** two-tape addition that does:
```
3263453436
3263615436
```
The augmented group has precisely one order-three factor. The first tape already has a pointwise-prime witness at 27,608,732,191, but the additional prime at +18 ruins adjacency. The second has no witness in the stated consecutive census. This identifies a focused two-tape search for actual 3-torsion without requiring all six original hexagon corners. Even finding those tapes separately would not certify simultaneous roots with the prescribed additive geometry.

## Replay

Enumerate the twenty masks by cap and (g_i+g_{i+4}) odd (the exact fourth-row parity criterion). On the indexed roots, pre-sieve the six common offsets by primes ≤2000; use the base-2 Fermat test strictly to discard candidates, then certify every full template candidate with exact trial division. The last step tests subsets in order of size and computes Smith factors as successive quotients of gcds of integer minors. Prefix and suffix signs can be reversed by multiplying columns by −1 and do not affect Smith factors.

```js
function scanHex(N,start=0){
 const B=271,M=2310,A=[[0,6,10,22,28],[0,6,10,18,28],[0,6,18,22,28]],C=[[28,36,46,52,60,66,78],[28,40,42,52,60,66,78],[28,40,46,52,60,66,78]];
 const W=Array.from({length:40},(_,i)=>2*i).filter(t=>[3,5,7,11].every(p=>(B+t)%p));
 const keys=[],names=[];
for(let mask=0;mask<1<<(W.length-2);mask++){let t=W.filter((_,j)=>j===0||j===W.length-1||((mask>>(j-1))&1));let g=t.slice(1).map((v,j)=>(v-t[j])/2);if(g.length<5||g.some(x=>x>6)||g.slice(4).some((x,j)=>((x+g[j])&1)===0))continue;keys.push(new Set(t));names.push(g.join(""));}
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
 return {N,keep,liveCommon,preHits,common,out:out.map(([x,t,k,e])=>[x,t,k.map(i=>names[i]),e])};
}
const r=scanHex(200000000,110000000);
if(JSON.stringify(r.out)!=="[[328201591681,[0,10,18,22,28,36,42,52,60,66,78],[\"5423435436\"],true],[333129091951,[0,10,18,22,28,40,42,52,60,66,78],[\"5423615436\"],true],[342251757811,[0,6,10,18,28,40,46,52,60,66,78],[\"3245633436\"],true]]")throw Error("exact scan");
const independently=x=>{const prime=y=>{if(y%2===0)return y===2;for(let p=3;p*p<=y;p+=2)if(y%p===0)return false;return y>1};const t=Array.from({length:79},(_,i)=>i).filter(i=>prime(x+i));let g=t.slice(1).map((i,j)=>(i-t[j])/2),r=g;for(let k=0;k<4;k++)r=r.slice(1).map((v,j)=>Math.abs(v-r[j]));return [x,t,g.join(""),r.join(""),(g[2]-g[5]+30)%3]};
if(JSON.stringify(r.out.map(x=>independently(x[0])))!=="[[328201591681,[0,10,18,22,28,36,42,52,60,66,78],\"5423435436\",\"111111\",2],[333129091951,[0,10,18,22,28,40,42,52,60,66,78],\"5423615436\",\"111111\",1],[342251757811,[0,6,10,18,28,40,46,52,60,66,78],\"3245633436\",\"111111\",1]]")throw Error("direct trial");
function liveSmith(tapes){
 const U=[...new Set(tapes.map(t=>t.slice(0,4)))],V=[...new Set(tapes.map(t=>t.slice(4)))], Z=[...new Set(tapes.map(t=>(+t[2]-+t[5]+30)%3))];
 const T=tapes.map(t=>{let r=Array(U.length+V.length+Z.length).fill(0n);r[U.indexOf(t.slice(0,4))]=1n;r[U.length+V.indexOf(t.slice(4))]=1n;r[U.length+V.length+Z.indexOf((+t[2]-+t[5]+30)%3)]=1n;return r});
 const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
 function det(A){A=A.map(r=>r.slice());let s=1n,b=1n;for(let i=0;i<A.length-1;i++){let j=i;while(j<A.length&&!A[j][i])j++;if(j===A.length)return 0n;if(j!==i){[A[j],A[i]]=[A[i],A[j]];s=-s;}for(let j=i+1;j<A.length;j++)for(let k=i+1;k<A.length;k++)A[j][k]=(A[i][i]*A[j][k]-A[j][i]*A[i][k])/b;b=A[i][i];}return s*A.at(-1).at(-1)}
 function subs(n,k){let a=[];function rec(X,i){if(X.length===k){a.push(X);return}for(let j=i;j<=n-(k-X.length);j++)rec(X.concat(j),j+1);}rec([],0);return a}
 let out=[1n];for(let k=1;k<=T.length;k++){let g=0n;outer:for(let i of subs(T.length,k))for(let j of subs(T[0].length,k)){g=gcd(g,det(i.map(r=>j.map(c=>T[r][c]))));if(g===1n)break outer;}if(!g)break;out.push(g);}
 return {tapes,U,V,Z,smith:out.slice(1).map((x,i)=>String(x/out[i]))};
}
function completion(L){const U=["3263","3245","3623","5423"],V=["453436","615436","633436","435436"];const full=U.flatMap(u=>V.map(v=>u+v)).filter(g=>{let r=g.split("").map(Number);for(let k=0;k<4;k++)r=r.slice(1).map((x,i)=>Math.abs(x-r[i]));return r.every(x=>x===1)});let rest=full.filter(x=>!L.includes(x)),best=rest.length+1,hit=[];for(let mask=0;mask<1<<rest.length;mask++){let x=rest.filter((_,i)=>(mask>>i)&1);if(x.length>best)continue;let d=liveSmith(L.concat(x)).smith.map(Number).reduce((a,b)=>a*b,1);if(d%3!==0)continue;if(x.length<best){best=x.length;hit=[];}hit.push([x,d]);}return {base:liveSmith(L),best,hit};}
const c=completion(["3623633436","5423453436","5423615436","3263435436","5423435436","3245633436"]);
if(c.base.smith.join()!=="1,1,1,1,1,1"||c.best!==2||JSON.stringify(c.hit)!=="[[[\"3263453436\",\"3263615436\"],3]]")throw Error("Smith tests");
```
