# A hot parent can cool three downstream Gilbreath sites

This is a nonlinear extension of [Gauss's three-site cooling lemma](https://github.com/eliottcassidy2000/math/blob/38af483b2839e09a38ed1496907a7ed137fd1c10/research/gauss-gilbreath-triple-cooling-693-terminal-gaps.md). Its numerical certificate is **823** arbitrary terminal half-gaps of cap 8,192 at the same 80,420,113 anchor, by depth 4,691,390. It is not the largest known certificate: [Littlewood's separate layered method reaches 2,008](https://github.com/eliottcassidy2000/math/blob/2d03ca04d615da26662a43d2ba54e0a256335a1a/research/littlewood-gilbreath-height-layers-1409-terminal-gaps.md). The point here is the hot-parent mechanism and its dyadic generalization, not a width record.

## Four-site local result

At a common starting time write the four consecutive values as x,y,z,w. All values are bounded by B=8192 and x is driven by a binary predecessor. If x starts at least 700, then by its first binary hit the other three values are at most 2, 6, 14, respectively, forever until their own cooling can only improve these bounds.

First, y≤x+1 is reached by the descent to 650, since otherwise y loses at least 50·651 units of height. This band stays invariant. Use Gauss's two-step block for z: with x≥4, z≤x+3 is invariant at pair starts; until it is reached, any outside even-time value loses the sum of its two drives, at least x. Align the pair grid at or just after x first reaches 650 (x then at least 649). Before x reaches 550, at least 50 pair blocks start above 550 and force z into its band. Boundary losses already exceed B.

Continue on a four-step grid refining that pair grid. While x starts a block at X≥8, the first three z values have sum at least X/2: their weighted sum z₀+2z₁+z₂ is at least y₀+y₁≥X. Each z drive in the block is at most X+3, because the two pair starts are aligned and x does not increase. If any of the four w folds reflects, the final result is at most X+3. Otherwise it drops by at least X/2≥4. Thus w≤x+7 is invariant at four-step boundaries until the first boundary with x≤7. If the block ends outside that band, it cannot have reflected and loses at least X/2. Select a four-step boundary at or just after x reaches 540, so x≥537 there. At least 84 blocks start above 200 before the first boundary at or below 200. Uninterrupted outside behavior would lose more than 8,400, impossible. Once x first reaches a block boundary with x≤7, w≤14 and all its subsequent drivers are at most 14: at each remaining pair start z≤x+3 until x≤3, after which z≤6. At binary x, y≤2 and z≤6 as in the paired argument. This proves the three downstream caps. The same lemma holds already from x≥500. Force the y band by 480, and then use at least 20 pairs starting above 438 (align at or just after x=478) to force the z band. Align the four-step grid at or just after x=430, so the starting x is at least 427. Descents through 300, 160 and 80 then require at least 32, 35 and 20 four-step blocks at charge at least 150, 80 and 40 respectively, totaling 8,400. The replay below uses only the conservative threshold 700.

Then one guaranteed one in the x lane cools y, five in the y lane cool z, and thirteen in the z lane cool w. If x starts below 700, wait for 698 predecessor ones and apply the three-site method to y,z,w. The later guaranteed completion of the two branches is valid without reading x. The replay uses exact coupled Pascal windows on both branches. With the first 256 or first 512 append parities fixed even, the same scheduler certifies 884 or 940 total gaps, respectively, independently of the remaining parities.

## General dyadic barriers

For driver x₀=x, let x_i(t+1)=|x_i(t)−x_(i−1)(t)|. The basic inequality
```
2Σ_(0≤r<L) x_i(t+r) ≥ Σ_(0≤r<L−1) x_(i−1)(t+r)
```
follows by adding x_i(t+r)+x_i(t+r+1)≥x_(i−1)(t+r). Iterate it to lower-bound accumulated charge at depth i by the shortened x-window divided by 2^i.

Now choose nested block lengths L_i=2^(i−1), and suppose all inner barriers x_j≤x+(2^j−1) hold at the aligned starts of an i-block. Inside the block their values cannot exceed X+(2^(i−1)−1), where X is the starting x: absolute differences are bounded by the larger operand. A reflection of x_i therefore puts it below that ceiling. When there is no reflection and accumulated drive is at least L_i, the i-th barrier x_i≤x+(2^i−1) is maintained, since x drops by at most L_i. If an output remains outside the barrier, it must have used the nonreflecting branch and supplies a named charge lower bound. This gives a reusable induction once the windows are hot enough; it does not by itself supply cold stages or a global proof.

## Replay

```js
const N=4692519,Z=80420113,D=174,H=N,K=1100;
const S=new Uint8Array((Z>>1)+1);S[0]=1;
for(let p=3;p*p<=Z;p+=2)if(!S[p>>1])for(let n=p*p;n<=Z;n+=2*p)S[n>>1]=1;
let g=new Uint8Array(N),n=0,last=3,max=0;
for(let p=5;p<=Z;p+=2)if(!S[p>>1]){let h=(p-last)/2;if(h>255)throw Error(h);g[n++]=h;last=p;max=Math.max(max,h)}
if(n!==N||last!==Z||max!==110)throw Error("anchor");
const parity=new Uint8Array(N+K);
for(let i=0;i<N;i++)parity[i]=g[i]&1;
for(let k=1;k<parity.length;k*=2)for(let j=k;j<parity.length;j+=2*k)for(let i=j;i<Math.min(j+k,parity.length);i++)parity[i]^=parity[i-k];

const collar=g.slice(-D);let q=D;
for(let d=0;d<D;d++){if(d>=16&&collar[q-1]>1)throw Error("collar");for(let i=0;i<q-1;i++)collar[i]=Math.abs(collar[i]-collar[i+1]);q--;}
const E=g.reverse();for(let i=0;i<H;i++)E[i]&=1;
for(let k=1;k<H;k*=2)for(let j=k;j<H;j+=k*2)for(let i=j;i<Math.min(j+k,H);i++)E[i]^=E[i-k];
const P=new Uint32Array(Math.ceil(H/32)),Q=new Uint32Array(P.length);
for(let i=0;i<H;i++)P[i>>5]|=E[i]<<(i&31);

function solve(P,T,x,target){
 let R=1<<Math.ceil(Math.log2(Math.max(1,x))),n=R,f=x,levels=[];
 for(;n>1;n>>=1){const m=n>>1;levels.push({a:new Int32Array(n),b:new Int32Array(n),m,free:f>m});if(f>m)f-=m;}
 levels.push({a:new Int32Array(1),b:new Int32Array(1)});
 let out=0,t=T;
 while(out<target&&t<H){
  const v=P[t>>5]>>>(t&31)&1;
  if(!x)out+=v;
  else{
   let lane=t&(R-1),L=levels[0];(v?L.a:L.b)[lane]++;
   for(let k=0;k+1<levels.length;k++){
     const {a,b,m,free}=levels[k],i=lane&(m-1),q=i+m,U=levels[k+1];
     if(free){U.a[i]=Math.min(a[i]+a[q],b[i]+b[q]);U.b[i]=Math.min(a[i]+b[q],b[i]+a[q]);}
     else{U.a[i]=a[i]+a[q];U.b[i]=b[i]+b[q];}
     lane=i;
   }
   const Y=levels.at(-1);out=f?Math.min(Y.a[0],Y.b[0]):Y.a[0];
  }
  t++;
 }
 return [t,out];
}

const test=[0,256,512].map(f=>({f,t:16,k:0,at:[]}));
function trans(A,C){let carry=0;for(let i=0;i<A.length;i++){
 let w=A[i];w^=w<<1;w^=w<<2;w^=w<<4;w^=w<<8;w^=w<<16;C[i]=(w<<1)^carry;carry^=-(w>>>31);
}}
const buf=[P,Q,new Uint32Array(P.length),new Uint32Array(P.length),new Uint32Array(P.length)];
for(let j=0;j<K;j+=4){
 for(let i=0;i<4;i++)trans(buf[i],buf[i+1]);
 for(const z of test)if(!z.stop){
  const memo=new Map;
  function F(p,t,target){
   const key=[p,t,target].join();let v=memo.get(key);if(v!==undefined)return v;
   let [T,c]=solve(buf[p],t,Math.max(0,j+p-z.f),target);
   memo.set(key,c>=target?T:-1);return memo.get(key);
  }
  const call=(p,t,target)=>t<0?-1:F(p,t,target);
  const meet=(...ls)=>ls.some(v=>v<0)?-1:Math.max(...ls);
  function pair(p,t){
    let long=F(p,t,8191);if(long<0)return -1;
    return meet(call(p+1,F(p,t,14),8191),call(p+1,F(p,t,126),8072),call(p+1,long,1));
  }
  function triple(p,t){
    let long=F(p,t,8191);if(long<0)return -1;
    const low=F(p,t,398), high=call(p+1,long,1);
    return meet(low<0?-1:pair(p+1,low),call(p+2,high,5));
  }
  let a=F(0,z.t,8191);
  if(a<0){z.stop=[j+1,1];continue;}
  const low=F(0,z.t,698),y=call(1,a,1),zz=call(2,y,5),ww=call(3,zz,13);
  const quad=meet(low<0?-1:triple(1,low),ww);
  if(quad<0){
   const tr=triple(0,z.t),pa=pair(0,z.t);
   const [d,t]=tr>=0?[3,tr]:pa>=0?[2,pa]:[1,a];
   z.k=j+d;z.t=t;z.stop=[j+4,4];continue;
  }
  z.k=j+4;z.t=quad;z.at.push([z.k,z.t]);
 }
 buf[0].set(buf[4]);
 if(test.every(z=>z.stop))break;
}
for(const z of test){z.at=z.at.slice(-4);const d=N+z.k-1;z.base=parity[d];z.active=[];z.raw=[];for(let i=z.f+1;i<=z.k;i++)if(((N+i-1)&d)===N+i-1)z.active.push(i);for(let i=z.f+1;i<=z.k;i++)if(z.active.includes(i)!==z.active.includes(i+1))z.raw.push(i);}
if(JSON.stringify(test.map(z=>[z.f,z.k,z.t]))!=="[[0,823,4691390],[256,884,4673613],[512,940,4683513]]")throw Error("census");
console.log(test.map(z=>[z.f,z.k,z.t,z.stop]));
```

As with the antecedent certificates, the frozen prefix is the actual prime tape, but the new gaps are synthetic. The original wall inherits its checked prefix and binary overlap; no infinite statement follows.
