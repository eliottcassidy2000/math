# Nonuniform warm start for the Gilbreath span compiler

Start with the true odd-prime prefix ending at p_n (p_0=3). Supply just S=(p_(n+K)−p_n)/2. The incoming K positive integer half-gaps have sum at most S. This is about hypothetical completions of a finite prime panel, not an estimate on infinite prime gaps.

The [nine-gap certificate](https://github.com/eliottcassidy2000/math/blob/855afdf7eaea84c74c638dd573baf7a2b71cc76c/research/shannon-gilbreath-nine-gap-span-and-three-wheel.md) used one common cap for the old drivers and the incoming simplex. A nonuniform warm start reduces its maximum block width from **940 to 926**, moving the witness from prime 9,739,309 to **13,010,197**. The last block failure stays n=287. The original exact fallback also applies: every prefix on which the original bound works still works under the strengthened bound below. Alternatively use the original fallback on any original block failure and add the 926 bound on the already-covered segment starting at n=288 (all the original early fallbacks read at most 287 entries).

For **ten** appends, the same safe block certificate covers every prefix n=366 through 1,048,566 with no wheel; max width **1,257** at prime **14,925,871**, n=966236. This tail assertion by itself does not cover the first 366 prefixes.

## Warm-start lemma

Before reaching the binary old-edge suffix, propagate a vector of individual upper bounds u, initialized with S−K+1 in every lane. This is an upper bound because the other K−1 gaps are positive. For exact old driver b update simultaneously:
```
u'_0 = max(b, u_0−b)
u'_i = max(u_i,u_(i−1))   (i>0).
```
Indeed the input lower bound 0 always applies, and these are the coordinatewise upper bounds for the absolute-difference sweep. Let h end the nonbinary head. Start the binary block transfer with G=max_i u_i and charges d_i=G−u_i. Its hypothesis H_i≤max(1,G−d_i) holds lane by lane. There is no need to pay repeatedly for a large old driver that has already been folded in a narrow part of the strip. The block rule in the [shared-phase compiler](https://github.com/eliottcassidy2000/math/blob/dd7e4b0518a2842ce36bbd26e4467ef953cc008a/research/gilbreath-eight-appends-234-width638-shared-phase-tropical-compiler.md) is monotone in the upper bounds, equivalently in the charges after rebaselining. Both terms preserve a common shift of all charges, so the warm start cannot weaken the original common-cap certificate.

The full replay checks the old edge binary beyond row 146: once the externally driven boundary at row 146 stays binary, the deeper suffix stays binary by induction. The packed XOR lane tracks those old entries exactly in the retained windows. When the block charges reach G−1, every updated lane is binary; the unread binary old suffix and the terminal finite triangle preserve this. This is a triangular bound contraction, not an inverse reconstruction from an absolute difference.

## Ten-gap startup obstruction

The first 101 prefixes (n=0,...,100) can be checked by enumerating all increasing endpoints within the span passing the three-prime wheel. Of **228,907** ten-gap tapes, exactly **one** fails. From p=167 it appends

```
169, 173, 179, 181, 187, 191, 193, 197, 199, 227
```

and gives bottom 2 at the tenth entry. The final endpoint 227 is the actual tenth future prime. Its only composite sites are 169=13² and 187=11·17. On these first 101 prefixes any one of the primes 11,13,17 repairs the failure. Conversely the pinned tape forces one of them, and the three square witnesses of the nine-gap theorem extend by appending the actual next prime to force 3,5,7 even among arbitrary prime-divisibility wheels. Consequently those are exactly the three minimum four-prime wheels on the first 101 prefixes. The ten-gap example does not refute Gilbreath: the hypothetical append list is not the actual consecutive-prime list.

## Replay

```js
function sweep(K,Q=1<<20,W=1312){
const N=18000000,H=146,L=16,B=1<<L,M=B-1,sieve=new Uint8Array(N+1),p=[];
for(let i=2;i*i<=N;i++)if(!sieve[i])for(let j=i*i;j<=N;j+=i)sieve[j]=1;
for(let i=3;i<=N&&p.length<=Q;i+=2)if(!sieve[i])p.push(i);
if(p.length!==Q+1||p[Q]!==16290089)throw Error("panel");
const prices=new Uint8Array(B*K),C=new Uint8Array(B*K);
const pop=x=>{x-=(x>>>1)&0x5555;x=(x&0x3333)+((x>>>2)&0x3333);return (((x+(x>>>4))&0x0f0f)*0x0101)>>>8&31};
const integrate=x=>{x^=x<<1;x^=x<<2;x^=x<<4;x^=x<<8;return x<<1&M};
for(let w=0;w<B;w++)prices[K*w]=pop(w);
for(let j=1;j<K;j++){
 let d=new Uint8Array(B).fill(255),q=new Uint16Array(B),head=0,end=0;
 for(let p=0;p<1<<j;p++){let z=0,a=p;for(let t=0;t<L;t++){z|=(a>>(j-1)&1)<<t;a=(a^(a<<1))&((1<<j)-1)}if(d[z]===255){d[z]=0;q[end++]=z}}
 while(head<end){let a=q[head++];for(let t=0;t<L;t++){let b=a^1<<t;if(d[b]===255){d[b]=d[a]+1;q[end++]=b}}}
 for(let w=0;w<B;w++){let a=w;for(let r=0;r<j;r++)a=integrate(a);prices[w*K+j]=d[a]}
}
for(let w=1;w<B;w++)for(let j=0;j<K;j++){let m=w,c=0;while(m){let r=31-Math.clz32(m&-m);if(r+j>=16)break;c++;m&=~((1<<(r+j+1))-1)}C[w*K+j]=c}
const A=new Uint32Array(W/32),E=new Int32Array(H+1),d=new Int16Array(K),u=new Int16Array(K);
let lastFail=0,best=0,wit=0,maxS=0,maxG=0,capFix=0,fail=[],early=[],minWidth=999999;
for(let n=1;n<=Q-K;n++){
 let x=(p[n]-p[n-1])/2,carry=x&1,S=(p[n+K]-p[n])/2;
 maxS=Math.max(maxS,S);
 if(n<=2000){let a=[x],y=x;for(let z of early){y=Math.abs(y-z);a.push(y)}early=a;}
 let h=0,md=0;for(let i=0;i<Math.min(n,H+1);i++){const y=E[i];E[i]=x;md=Math.max(md,x);if(x>1)h=i+1;x=Math.abs(x-y)}
 if(E[Math.min(n-1,H)]>1)throw Error("binary onset "+n);
 let G=S-K+1;u.fill(G);
 for(let t=0;t<h;t++){for(let i=K-1;i>0;i--)u[i]=Math.max(u[i],u[i-1]);u[0]=Math.max(E[t],u[0]-E[t]);}
 G=0;for(let i=0;i<K;i++)G=Math.max(G,u[i]);
 for(let j=0;j<A.length;j++){let z=A[j];z^=z<<1;z^=z<<2;z^=z<<4;z^=z<<8;z^=z<<16;A[j]=(z<<1)^(carry?-1:0);carry^=z>>>31;}
 for(let i=0;i<K;i++)d[i]=G-u[i];let end=h,lim=Math.min(n,W),ok=false;
 for(let t=h;t+16<=lim;t+=16){let j=t>>>5,s=t&31;let w=((A[j]>>>s)|(s?A[j+1]<<(32-s):0))&65535;let pref=32767,v=w*K,min=32767;
 for(let i=0;i<K;i++){let a=d[i],z=Math.min(a+prices[v+i],pref);pref=Math.min(pref,a);d[i]=Math.max(z,pref+C[v+i]);min=Math.min(min,d[i])}
 if(min>=G-1){end=t+16;ok=true;break;}}
 if(!ok){lastFail=n;if(n<=2000)fail.push({n,p:p[n],S,G,E:early.slice()});}else if(end>best){best=end;wit=n;}minWidth=Math.min(minWidth,end);
}
return {K,Q,W,lastFail,best,wit,prime:p[wit],witS:(p[wit+K]-p[wit])/2,maxS,maxG,capFix,fail};}

for (const [k,w,n,h,f] of [[9,926,849878,287,215],[10,1257,966236,365,269]]) {
  const r=sweep(k);
  if (r.best!==w || r.wit!==n || r.lastFail!==h || r.fail.length!==f) throw Error("width");
  console.log(k,r.best,r.prime,r.lastFail);
}
```

Startup replay:

```js
function startup(K,N,QS){const IDX=new Set(Array.from({length:N+1},(_,i)=>i));
const sv=new Uint8Array(20000),P=[];
for(let i=2;i*i<sv.length;i++)if(!sv[i])for(let j=i*i;j<sv.length;j+=i)sv[j]=1;
for(let i=3;i<sv.length;i+=2)if(!sv[i])P.push(i);
const append=(E,x)=>{let u=[x];for(let y of E){x=Math.abs(x-y);u.push(x)}return u};
let E=[],result=[];
for(let n=0;n<=N;n++){if(n)E=append(E,(P[n]-P[n-1])/2);if(!IDX.has(n))continue;
 let p=P[n],S=(P[n+K]-p)/2,A=[];
 for(let i=1;i<=S;i++)if(QS.every(q=>p+2*i===q||(p+2*i)%q))A.push(i);
 let nodes=0,tested=0,bads=[];const t=[];
 function rec(d,j,last){if(t.length===K){tested++;return null;}let room=K-t.length;
 for(let i=j;i<=A.length-room;i++){let x=A[i]-last,u=append(d,x);t.push(x);
 if(u.at(-1)>1)bads.push({t:[...t,...A.slice(i+1,i+room).map((a,z)=>a-A[i+z])],bottom:u.at(-1)});
 nodes++;if(nodes>5e6)throw Error("cap "+n);
 let b=rec(u,i+1,A[i]);if(b)return b;t.pop();
 }return null;}
 let bad=rec(E,0,0);result.push({n,p,S,tested,nodes,bad,bads});
}return result;}
for(const [Q,w,nb] of [[[3,5,7],228907,1],[[3,5,7,11],64961,0],[[3,5,7,13],40787,0],[[3,5,7,17],65436,0]]) {
 let R=startup(10,100,Q), A=R.flatMap(r=>r.bads.map(b=>({p:r.p,S:r.S,...b})));
 if(R.reduce((s,r)=>s+r.tested,0)!==w||A.length!==nb)throw Error("startup");
 if(nb&&(A[0].p!==167||A[0].S!==30||A[0].bottom!==2||A[0].t.join()!=="1,2,3,1,3,2,1,2,1,14"))throw Error("witness");
}
```
