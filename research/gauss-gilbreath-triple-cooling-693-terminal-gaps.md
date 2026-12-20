# Triple cooling certifies 693 unknown terminal half-gaps at cap 8192

Freeze the actual old prime tape through **80,420,113**, as in [Erdős's 502-gap paired certificate](https://github.com/eliottcassidy2000/math/blob/1038afb752c28b256461ad433721bc2dd3831a05/research/erdos-gilbreath-paired-cooling-502-terminal-gaps.md). Now append **693 arbitrary positive synthetic half-gaps at most 8,192**, with no parity assumption. All columns permanently cool by depth **4,675,640**, earlier than the old right-diagonal length 4,692,519. The same [prime-2 transfer](https://github.com/eliottcassidy2000/math/blob/fefdf10d46b53e5f2164c14a1acc39a8fad03303/research/shannon-gilbreath-264-terminal-gaps-original-left-wall.md) keeps all original leftmost values equal to one through the new apex, drawing on no parity reads. The distinct normalized apex at 4,693,211 is 1 XOR the 64 named appends in the replay. This is a finite certificate with fixed ancestry, not an optimal limit or a proof of the infinite conjecture.

## Local three-site lemma

Let successive values be x,y,z, with x driven from the left by a binary signal. Global magnitude cap B=8192 is invariant under absolute differences. If x starts at 400 or above, by the time it descends to 350 the band y≤x+1 has been entered: remaining outside forces subtraction of at least 400+399+…+351, more than B. The band stays invariant, including once x is binary.

Now pair time steps. At the beginning of a pair let the first value be x≥4, its value after the pair x''≥x−2, and let y,w be the two successive drives of z. Both drives are at most x+1 because of the band, and y+w=y+|y−x|≥x. For 0≤z≤x+3, the two-fold output `||z−y|−w|` is at most max(x+1,3): split at z=y, and bound the endpoint values of the two absolute-affine branches. This is at most x''+3, so the coarser band z≤x+3 is invariant at pair boundaries. If z remains outside that band, no reflected component can land outside on the right, since its height is at most max(y,w)≤x+1≤x''+3. It therefore loses y+w≥x per pair. As x falls from 350 to below 250 there are at least 50 such pairs at x≥250, more than enough to force entry. At the first subsequent pair boundary with x≤3, the band gives z≤6; afterward y≤4 and z≤6 persists. When x is binary, y≤2, so **one** more one in the x lane cools y and **five** ones in the y lane cool z.

If x starts below 400, spend at most 398 ones to make it binary, then certify y,z by the two-site method. For that method, at first height a≥1 the child value upon hitting binary is bounded by max(2,B−(2+⋯+a)): while outside the band it loses each intervening height at least once. Group the initial first value into 0…15, 16…127, and 128…8192 to price the two deadlines. In the first group only the crude global cap is used. This three-way refinement alone raises the paired run to 508 columns; the three-site argument is what raises it to 693. Every window uses the existing exact Pascal lane oracle, minimizing over all unknown append parities. The latest of the applicable finishing times is taken without observing any branch.

```js
const run=()=>{const X=80420113,N=4692519,K=800,B=8192,z=new Uint8Array((X>>1)+1);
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
const raw=E.slice();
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
function branch(j,seed,lo,hi){
  let e=finish(j,seed,hi-1);
  if(e.out<hi-1)return {t:N,out:0,fail:true};
  const spent=lo*(lo+1)/2-1,target=Math.max(1,B-spent-1);
  const a=finish(j+1,e,target);
  return a.out<target?{...a,fail:true}:a;
}
function pair(j,state){
 const f=finish(j,state,B-1);
 if(f.out<B-1)return {fail:true,t:N};
 const win=[branch(j,state,1,15),branch(j,state,16,127),finish(j+1,f,1)];
 if(win.some(v=>v.fail)||win[2].out<1)return {fail:true,t:N};
 return win.reduce((a,b)=>a.t>b.t?a:b);
}
function triple(j,state){
 const f=finish(j,state,B-1);
 if(f.out<B-1)return {fail:true,t:N};
 const l=finish(j,state,398);
 if(l.out<398)return {fail:true,t:N};
 const a=pair(j+1,l);
 const y=finish(j+1,f,1);
 const z=finish(j+2,y,5);
 if(a.fail||y.out<1||z.out<5)return {fail:true,t:N};
 return a.t>z.t?a:z;
}
let j=0, history=[];
for(;j<K-2;j+=3){let v=triple(j,state);if(v.fail)break;state=v;history.push([j+3,state.t]);}
let parityBase=0;for(let s=N+j-1;;s=(s-1)&(N+j-1)){if(s<N)parityBase^=raw[N-1-s];if(s===0)break;}
return {j,time:state.t,history:history.slice(-8),parityBase,mask:Array.from({length:j},(_,i)=>i+1).filter(i=>((N+i-1)&(N+j-1))===N+i-1)};
};
if(JSON.stringify(run())!=="{\"j\":693,\"time\":4675640,\"history\":[[672,4521219],[675,4543220],[678,4565414],[681,4587440],[684,4609427],[687,4631457],[690,4653589],[693,4675640]],\"parityBase\":1,\"mask\":[474,475,476,477,482,483,484,485,490,491,492,493,498,499,500,501,538,539,540,541,546,547,548,549,554,555,556,557,562,563,564,565,602,603,604,605,610,611,612,613,618,619,620,621,626,627,628,629,666,667,668,669,674,675,676,677,682,683,684,685,690,691,692,693]}")throw Error("triple schedule");
```
