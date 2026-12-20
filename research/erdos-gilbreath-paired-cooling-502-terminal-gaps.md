# Paired cooling certifies 502 arbitrary terminal half-gaps

**Finite exact.** Freeze the 4,692,519 consecutive odd-prime half-gaps from 3 through **80,420,113**. Append **502** arbitrary positive integer half-gaps of size at most **8,192**, with no parity conditions. All appended columns are permanently binary by depth **4,688,800**, leaving **3,719** steps before the old right diagonal ends. The original prime-2 left wall remains all ones through the new apex without reading any of the appended parities. This uses the old collar and the [left-wall transfer](shannon-gilbreath-264-terminal-gaps-original-left-wall.md). It is a fixed-ancestry certificate, not an infinite prime-gap or Gilbreath proof.

The normalized apex at depth 4,693,020 is the XOR of just eight appended parities, those at positions **474, 478, 482, 486, 490, 494, 498, 502**, with no fixed offset. The actual 502 consecutive prime gaps after the anchor end at 80,429,759, have maximum half-gap 76, and give normalized apex 1. These last facts are included as a check, not used in the synthetic proof.

## The parent cools its child while it is still hot

The [266-gap certificate](littlewood-gilbreath-exact-pascal-lanes-266-free-gaps.md) waited for each predecessor to be binary before counting its useful action. Instead certify two adjacent sites simultaneously. With the predecessor's predecessor already binary, let the pair values be x,y; the step is x'=|x−h|, y'=|y−x| with h∈{0,1}. Put B=8192 and split at x=128.

- If x starts below 128, at most 127 guaranteed binary ones cool x, then 8191 more ones in **the x lane** cool y.
- If x starts at 128 or higher, charge 8191 ones to cool x, but afterward **only one** one in the x lane is needed. Indeed the band y≤x+1 is invariant (for x≥1, |y−x|≤x≤x'+1). If y still exceeds 2 when x first reaches 1, it must have remained outside the band from x=128 until then. Each such step subtracts x from y. Those steps visit every integer 128 down through 2, contributing at least 8255, more than B−2. This contradicts the global magnitude cap. Once x is binary the resulting bound y≤2 persists even if the worst-case time bound for x is later than its actual first hit.

The two branch costs are evaluated with the **same** exact Pascal lane oracle, and the later stopping time is used for the next pair. The oracle can minimize each charge window over every appended parity vector, so the result does not require knowing which case actually holds. The 503rd gap is not certified by the next pair's first-site test, which sees just 1296 guaranteed charges; this does not show 502 is optimal. The sum over the falling staircase replaces a second full serial budget. This is a forward, first-hit counterpart of the [alternating reverse-fold bands](erdos-gilbreath-row129-band-radii-alternating-diagonal.md), not a claim about realizing the synthetic extremizers with prime gaps.

## Replay

The cited fixed-ancestry calculation certifies the old right diagonal binary by depth 16. The replay computes its parity from the exact prime tape, uses Littlewood's weighted Lucas recursion, and computes both paired deadlines. The full apex parity follows from Lucas's submask rule because the apex is already binary.

```js
const X=80420113,N=4692519,K=504,B=8192,z=new Uint8Array((X>>1)+1);
z[0]=1;
for(let p=3;p*p<=X;p+=2)if(!z[p>>1])for(let q=p*p;q<=X;q+=2*p)z[q>>1]=1;
const E=new Uint8Array(N);let at=N,last=3,max=0;
for(let p=5;p<=X;p+=2)if(!z[p>>1]){
 const gap=(p-last)/2;max=Math.max(max,gap);E[--at]=gap&1;last=p;
}
if(at||last!==X||max!==110)throw Error("anchor");
const d=N+501;
let base=0;for(let s=d;;s=(s-1)&d){if(s<N)base^=E[N-1-s];if(s===0)break;}
const active=Array.from({length:502},(_,i)=>i+1).filter(i=>((N+i-1)&d)===N+i-1);
if(base!==0||active.join()!=="474,478,482,486,490,494,498,502")throw Error("apex read");
for(let h=1;h<N;h*=2)for(let i=0;i<N;i+=2*h)
 for(let j=i+h;j<Math.min(i+2*h,N);j++)E[j]^=E[j-h];

const keep=(1n<<BigInt(K))-1n;
function finish(j,seed,target){
 let {W,t}=seed;
 let R=1<<Math.ceil(Math.log2(Math.max(1,j))), f=j, n=R, levels=[];
 while(n>1){
   levels.push({a:new Int32Array(n),b:new Int32Array(n),m:n>>1,free:f>(n>>1)});
   if(f>(n>>1))f-=n>>1;n>>=1;
 }
 levels.push({a:new Int32Array(1),b:new Int32Array(1)});
 let out=0,mask=j?1n<<BigInt(j-1):0n;
 while(out<target&&t<N){
   if(j===0)out+=E[t];
   else {
     let lane=t&(R-1),L=levels[0];(W&mask?L.a:L.b)[lane]++;
     for(let k=0;k+1<levels.length;k++){
       let {a,b,m,free}=levels[k], i=lane&(m-1), q=i+m,U=levels[k+1];
       if(free){U.a[i]=Math.min(a[i]+a[q],b[i]+b[q]);U.b[i]=Math.min(a[i]+b[q],b[i]+a[q]);}
       else {U.a[i]=a[i]+a[q];U.b[i]=b[i]+b[q];}
       lane=i;
     }
     let L0=levels.at(-1);out=f?Math.min(L0.a[0],L0.b[0]):L0.a[0];
   }
   W=(W^(W<<1n)^BigInt(E[t]))&keep;
   t++;
 }
 return {W,t,out};
}
let state={W:0n,t:0};while(state.t<16){state.W=(state.W^(state.W<<1n)^BigInt(E[state.t]))&keep;state.t++;}
const S=128; if(S*(S+1)/2-1<B-2)throw Error('threshold');
let j=0;
for(;j<K-1;j+=2){
 const f=finish(j,state,B-1);
 if(f.out<B-1){if(j!==502||f.out!==1296)throw Error("stop");break}
 const e=finish(j,state,S-1), a=finish(j+1,e,B-1),b=finish(j+1,f,1);
 if(a.out<B-1||b.out<1)throw Error("pair stop");
 state=a.t>b.t?a:b;

}
if(j!==502||state.t!==4688800)throw Error("frontier");
let prev=X, nPrime=0, apex=0, cap=0;
for(let p=X+2;nPrime<502;p+=2){
 let isPrime=true;
 for(let q=3;q*q<=p;q+=2)if(p%q===0){isPrime=false;break;}
 if(!isPrime)continue;
 let gap=(p-prev)/2;prev=p;nPrime++;
 cap=Math.max(cap,gap);if(active.includes(nPrime))apex^=gap&1;
}
if(prev!==80429759||cap!==76||apex!==1)throw Error("actual append check");
console.log({pairs:j/2,depth:state.t,active,apex,prev,cap});
```
