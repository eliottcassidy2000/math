# Identical actual folds and gcd data can require zero, one, or two available witnesses

The [prescribed-mask example](https://github.com/eliottcassidy2000/math/blob/e2d37e858ff15d8755a9f839957727d1e4b22def/research/gilbreath_identical_exact_gcd_data_all_capped_anchor_costs_20261214.md) varies the private factors while holding the gcd data fixed. Here the two marks are **exactly the two unpaid addresses selected by the actual old cutoff**, at the one-short cap.

All three launches below are 59 mod 60, have genuine next-prime gap 14, and have identical exact old cutoff word `(5,1,0,3)`. The core is [0,9] with maximum final height 3. On trial addresses 0 through 7, the final heights are `(1,0,1,2,3,2,3,2)`. Thus at cap 2, the genuine half-gap 7 is already paid and the full earlier unpaid mask is {4,6}. Its two labels survive the wheel through 5 and have gcd exactly 1 in all three cases.

| Consecutive primes | Mark at 4 (least factor) | Mark at 6 (least factor) | Minimum with positive anchors <1024 |
|---|---:|---:|---|
| 86,399 → 86,413 | 86,407 (71) | 86,411 (13) | **1**, anchor 923 |
| 467,699 → 467,713 | 467,707 (113) | 467,711 (43) | **2**, anchors 113 and 43 |
| 1,310,279 → 1,310,293 | 1,310,287 (11) | 1,310,291 (1091) | **Impossible** |

A single anchor serving both pairwise coprime targets must contain one prime factor from each, and hence is at least the product of the two least factors. If that product is too large but both individual least factors are affordable, two anchors suffice. If a least factor is itself at least the cap, no bank of any size works. Thus the observed change cannot be recovered even from the *entire trial-height function* determined by the real old word, together with the wheel phase, genuine gap and exact gcd of the marks. The absolute launch labels differ; the full historical prime tapes do not coincide.

The replay follows the [packed actual cutoff algorithm](https://github.com/eliottcassidy2000/math/blob/d08bc52667611d0a1b7806b07142f2aacdc87247/research/gilbreath_packed_pascal_cutoff_rank_select_20261214.md). Along the scan through 16 million it also verifies 104 distinct **keys** with all three costs, where a key fixes the old word, genuine half-gap, mod-60 phase, two wheel-surviving unpaid addresses, their gcd, and the chosen cap. A key may reuse launches with other caps; this is not a count of disjoint corridor triples. The displayed example has no extra unpaid address even before the wheel.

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
 const CAPS=[64,96,128,192,256,384,448,512,640,768,1024,1536,2048];const tally=new Map;let keyWins=new Map, long=0;const gcd=(x,y)=>y?gcd(y,x%y):x;
 const lpf=x=>{for(let i=1;p[i]*p[i]<=x;i++)if(x%p[i]===0)return p[i];return x;};
 let a=[1];for(let k=2;k<=start;k++){let b=[p[k]-p[k-1]];for(let v of a)b.push(Math.abs(b.at(-1)-v));a=b;}
 if(a.pop()!==1)throw Error("initial wall");
 let c=a.findLastIndex(x=>x>2)+1;
 let old={D:a.slice(0,c).map(v=>v/2),E:c};
 let sum=0,actual=0,projected=0,fetches=0,max=0,where=0,increases=0,big=0,largestRiseAt=0, largestDrop=0;
 for(let k=start+1;k<p.length;k++){
   let u=(p[k]-p[k-1])/2,t=0,lastHot=u>1?0:-1,A=[u],n=k-2;
   if(c&&u>=5){
     const D=Array.from({length:c},(_,j)=>{
      if(j<old.D.length)return old.D[j];
      const b=(j>>5)-old.S;
      return old.h-(old.pref[b]+pc(old.M[b]&mask((j&31)+1)));
     });
     const s=D.reduce((a,b)=>a+b,0),R=D.reduce((r,d)=>Math.max(d,r-d),s);
     const fold=a=>D.reduce((x,d)=>Math.abs(x-d),a);
     if(u<=s&&R>=2&&fold(u)<R){
      const P=p[k-1],marks=[];
      for(let a=1;a<u;a++)if(fold(a)===R){const w=lpf(P+2*a);if(w>5)marks.push([a,P+2*a,w]);}
      for(let i=0;i<marks.length;i++)for(let j=i+1;j<marks.length;j++){
        const A=marks[i],B=marks[j],q=gcd(A[1],B[1]),l=q===1?Infinity:lpf(q),cap1=Math.min(l,A[2]*B[2]),cap2=Math.max(A[2],B[2]);
        if(marks.length!==2)continue;
        const gkey=[D.join("."),u,P%60,A[0],B[0],q].join(",");
        for(const L of CAPS){
          const r=cap1<L?1:cap2<L?2:0,key=gkey+":"+L;
          let seen=tally.get(key);if(!seen)tally.set(key,seen=[]);
          if(!seen[r])seen[r]={P,next:p[k],A,B,q,L,D,s,R,cap1,cap2};
          if(seen[0]&&seen[1]&&seen[2]&&!keyWins.has(key)){keyWins.set(key,seen);if(q>1)long++;}
        }
      }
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
 return {keyWins:[...keyWins.values()],long,ends:p.at(-1),n:p.length-1-start,sum,actual,projected,fetches,max,where,increases,big,largestRiseAt,largestDrop};
}

const a=run(16000000);
if(a.keyWins.length!==104)throw Error("census");
const first=a.keyWins[0];
if(first.map(v=>v.P).join()!=="1310279,86399,467699"||
   first.some(v=>v.D.join()!=="5,1,0,3"||v.q!==1||v.L!==1024))throw Error("fixture");
console.log(first);
~~~

This is a finite obstruction to estimating anchor cost from fixed visible data, not a failure when the original full reserve is used and not a proof or counterexample to Gilbreath's conjecture.
