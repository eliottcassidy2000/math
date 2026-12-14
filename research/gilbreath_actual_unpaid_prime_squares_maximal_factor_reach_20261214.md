# Actual one-short Gilbreath folds select prime squares

The prescribed-mask sieve does not say what the long fold selects. The finite answer for the [one-short test](https://github.com/eliottcassidy2000/math/blob/f243af84daff6676dfc5d5ee77df579fefb26eef/research/gilbreath_sparse_jump_wheel_fold_inverse_decoder_20261214.md) is now stronger than merely finding a rough composite: the actual cutoff can select a **prime square**, attaining the largest possible least prime factor relative to label size.

At the consecutive launch **61,669,607 → 61,669,667**, the cutoff drivers are

`(9,2,6,5,0,2,1,1,1,6,3)`.

The ray core is [0,36] and its final height range is [0,3]. With the one-short cap 2, the genuine half-gap 30 arrives at height 0, while earlier address 1 arrives at height 3. Its label is **61,669,609 = 7853²**. The smallest complete wheel that excludes this particular false mark needs prime 7853. A bank of other odd labels cannot share any factor with it at physical half-distance less than 7853: differences are even, and exactly ±2·7853 attains the limiting physical distance. The full symmetric window out to **873 prime launches** either way is contained between those two limits. Its endpoints are 61,654,249 and 61,685,303, whereas the first possible same-factor odd labels are 61,653,903 and 61,685,315. This includes all odd labels in those complete gaps, not just selected trial marks. It assumes no label from outside the window is preloaded.

Examples at two other scales are **96,703 → 96,731**, where address 9 selects 96,721=311²; and **63,218,399 → 63,218,411**, where address 1 selects 63,218,401=7951² while the true successor is paid. An independent dense 250-deep suffix calculation reproduces the three shallow driver words. Global cutoff and successor validation uses the packed prime-tape scan below.

## Finite counts and definitions

We scan after the startup prime 38,873 through 63,999,979. The two input families are prime squares and products of distinct odd primes q<r≤1.01q. The products are grouped inside their actual consecutive-prime corridor, not selected by predeclaring a gap address.

| Filter | Squares | Near-balanced distinct products |
|---|---:|---:|
| In the scanned corridors | 962 | 4,062 |
| True half-gap in old ray core and final range endpoint R≥2 | 897 | 3,721 |
| True half-gap paid at cap R−1 | 704 | 2,888 |
| Earlier product arrives at R and so is unpaid | **106** | **553** |

The old right-edge suffix and cutoff are computed using the [packed Pascal rank/select implementation](https://github.com/eliottcassidy2000/math/blob/d08bc52667611d0a1b7806b07142f2aacdc87247/research/gilbreath_packed_pascal_cutoff_rank_select_20261214.md). For the exact old driver word D, let S=sum D. The image of the integer interval [0,S] after all folds is [0,R], obtained by iterating h←max(d,h−d) from h=S. At each step the previous interval contains d because its upper endpoint is at least the sum of all remaining drivers. This yields the height test with no guessed profile. The square/factor sharing implication is exact elementary arithmetic, not a statistical inference.

This is a finite obstruction for **fold-selected false marks** in a specific sufficient certificate with a deliberately reduced budget. It does not assert infinitely many square marks, failure with the actual full reserve, or failure of Gilbreath. Direct factoring or an anchor prepared outside the window can still clear the square.

## Replay

~~~js
const mask=k=>k===32?0xffffffff: (2**k-1)>>>0;
function pc(x){x-=((x>>>1)&0x55555555);x=(x&0x33333333)+((x>>>2)&0x33333333);return Math.imul((x+(x>>>4))&0x0f0f0f0f,0x01010101)>>>24;}
function rev(x){x=((x>>>1)&0x55555555)|((x&0x55555555)<<1);x=((x>>>2)&0x33333333)|((x&0x33333333)<<2);x=((x>>>4)&0x0f0f0f0f)|((x&0x0f0f0f0f)<<4);x=((x>>>8)&0x00ff00ff)|((x&0x00ff00ff)<<8);return ((x>>>16)|(x<<16))>>>0;}
function low(x){x^=(x&0x55555555)<<1;x^=(x&0x33333333)<<2;x^=(x&0x0f0f0f0f)<<4;x^=(x&0x00ff00ff)<<8;x^=(x&0x0000ffff)<<16;return x>>>0;}
function get(B,i){let s=i-31,j=s>>5,r=s&31;return rev(r?((B[j]>>>r)|(B[j+1]<<(32-r))):B[j]);}
function proj(B,i,H){let j=H,x=0;for(;;){x^=get(B,i-(j<<5));if(j===0)break;j=(j-1)&H;}return low(x);}
function build(lim){
 let s=new Uint8Array(lim+1),p=[];
 for(let j=2;j<=lim;j++)if(!s[j]){p.push(j);for(let q=j*j;q<=lim;q+=j)s[q]=1;}
 let B=new Uint32Array((p.length+31)>>5);
 p.forEach((v,i)=>{if((v>>1)&1)B[i>>5]|=1<<(i&31);});return {p,B};
}
function run(lim) {
 const {p,B}=build(lim),start=p.indexOf(38873);
 const map=new Map;
 function at(v){let a=0,b=p.length;while(a<b){const m=(a+b)>>1;if(p[m]<v)a=m+1;else b=m;}return a;}
 for(let i=1;p[i]*p[i]<lim;i++){
  for(let j=i;p[j]<=1.01*p[i]&&p[i]*p[j]<lim;j++){
   const a=p[i]*p[j],k=at(a);if(k<=start||k>=p.length)continue;
   const arr=map.get(k)||[];arr.push({a,fac:[p[i],p[j]]});map.set(k,arr);
  }
 }
 const hist={all:[0,0],core:[0,0],paid:[0,0],unpaid:[0,0]}, observations=[];
 let a=[1];for(let k=2;k<=start;k++){let b=[p[k]-p[k-1]];for(let v of a)b.push(Math.abs(b.at(-1)-v));a=b;}
 if(a.pop()!==1)throw Error("initial wall");
 let c=a.findLastIndex(x=>x>2)+1;
 let old={D:a.slice(0,c).map(v=>v/2),E:c};
 let sum=0,actual=0,projected=0,fetches=0,max=0,where=0,increases=0,big=0,largestRiseAt=0, largestDrop=0;
 for(let k=start+1;k<p.length;k++){
   let u=(p[k]-p[k-1])/2,t=0,lastHot=u>1?0:-1,A=[u],n=k-2;
   if(map.has(k)){
     const D=Array.from({length:c},(_,j)=>{
      if(j<old.D.length)return old.D[j];
      const b=(j>>5)-old.S;
      return old.h-(old.pref[b]+pc(old.M[b]&mask((j&31)+1)));
     });
     const s=D.reduce((a,b)=>a+b,0), R=D.reduce((r,d)=>Math.max(d,r-d),s);
     const fold=a=>D.reduce((x,d)=>Math.abs(x-d),a);
     for(const item of map.get(k)){
      const z=+(item.fac[0]!==item.fac[1]);hist.all[z]++;
      if(u>s||R<2)continue;hist.core[z]++;
      const q=fold(u);if(q>=R)continue;hist.paid[z]++;
      const a=(item.a-p[k-1])/2,f=fold(a);
      if(f===R){hist.unpaid[z]++;observations.push({L:p[k-1],H:p[k],halfGap:a,g:u,R,s,D,after:[f,q],rank:Math.min(k-1-at(item.a-2*item.fac[0]+1),at(item.a+2*item.fac[0])-(k-1)-1),...item});}
     }
   }
   for(;t<c;t++){
     let v;
     if(t<=old.E && t<old.D.length)v=old.D[t];else{
       const b=(t>>5)-old.S;
       v=old.h-(old.pref[b]+pc(old.M[b]&mask((t&31)+1)));
     }
     u=Math.abs(u-v);A.push(u);if(u>1)lastHot=t+1;
   }
   actual+=t;let C=lastHot+1;
   if(u<=1){old={D:A,E:C};}
   else {
     const E=t,h=u,S=(E+1)>>5;
     let M=[],pref=[],paid=0,need=h-1,H=S;
     for(;;H++){
       const lo=H<<5,from=Math.max(0,E+1-lo),to=Math.min(32,n+1-lo);
       if(to<=from)throw Error(JSON.stringify({k,p:p[k],c,u,paid,need,H,n}));
       const z=proj(B,k-1,H)&(mask(to)^mask(from));
       projected++;fetches+=1<<pc(H);pref.push(paid);M.push(z);
       const add=pc(z);
       if(paid+add>=need){
         let r=z,j=need-paid;while(--j)r&=r-1;
         C=lo+31-Math.clz32(r&-r);
         t=C;break;
       }
       paid+=add;
     }
     old={D:A,E,h,S,M,pref};increases++;
   }
   if(C-c>big){big=C-c;largestRiseAt=p[k];}largestDrop=Math.max(largestDrop,c-C);
   if(t!==Math.max(c,C))throw Error("trace");
   c=C;sum+=t;if(t>max){max=t;where=p[k];}
 }
 return {hist,observations,ends:p.at(-1),n:p.length-1-start,sum,actual,projected,fetches,max,where,increases,big,largestRiseAt,largestDrop};
}

const r=run(64000000);
const squares=r.observations.filter(x=>x.fac[0]===x.fac[1]);
const best=squares.reduce((a,b)=>a.rank>=b.rank?a:b);
if(r.ends!==63999979||r.n!==3780990||r.hist.unpaid.join()!=="106,553"||
   best.a!==61669609||best.rank!==873||best.after.join()!=="3,0")throw Error("replay");
console.log(r.hist,squares[0],best,squares.at(-1));
~~~
