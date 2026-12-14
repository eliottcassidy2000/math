# Packed Pascal rank/select for the adaptive prime-wall cutoff

[Euler's cutoff-variation identity](https://github.com/eliottcassidy2000/abstract-structures/blob/a735550c65383937eacdafacdabd19d6a328b801/cards/marked-ray-escape/gilbreath-lazy-cutoff-excess-and-parity-select.md) replaces all integral folds after the old cutoff by a request for a particular one in the old binary suffix. The [lazy parity implementation](https://github.com/eliottcassidy2000/math/blob/2e53541a05cfe7c627c7e0a3794ebc553da4fd2f/research/gilbreath_lazy_binary_tail_prime_parity_queries_20261214.md) recovered individual drivers by a Lucas XOR. Here a whole aligned block is recovered at once, and an increasing cutoff stores a compressed rank expression for the next update instead of expanding the plateau.

## Physical block addresses and exact word read cost

Let q_s be the backward prime-label parity stream at the old endpoint, and put y_d=XOR_(s subset d)q_s, where subset denotes binary submask. Then y_(j+1) is the parity of old driver j. Use B=2^b as word width, and write d=BH+l with 0≤l<B. To recover the B consecutive output bits in block H:

1. XOR the raw B-bit words at high addresses U that are submasks of H. The resulting word has low-position bit v_m=XOR_(U subset H)q_(BU+m).
2. Apply the ordinary low Boolean zeta transform in place, so y_(BH+l)=XOR_(m subset l)v_m. On a bit word this takes exactly b successive masked shifts and XORs.

This follows from independence of the upper and lower submask choices. The bit indices are situated: the word stream must run backward from this exact prime endpoint. In the replay, each backward word is obtained from at most two aligned forward words and a bit reversal. For an unrestricted raw label oracle, the 2^popcount(H) backward-word reads are optimal for recovering the *full* output block: change an unread eligible word and the invertible low zeta transform changes the output. This is not a lower bound for a particular rank threshold or for prime labels satisfying extra information. The b=5 version is exactly the 32-bit code below.

## Carry the new row as a rank expression

Trace the new half-gap integrally only up to the old cutoff E. If its arrival h there is hot, set k=h−1, read old parity blocks in increasing order, and use popcount to spend k. In the decisive word, select the kth remaining 1; its coefficient address d=j+1 is the new cutoff C. Between E and C the new exact arrival at depth t is h minus the count of old ones with coefficient address in [E+1,t]. Store those bit words and block prefix counts, so each later lookup needs one masked popcount, not a replay of the integer folds. If the shallow arrival at E is already binary, the last hot site in the exact shallow trace determines the new cutoff in the ordinary way. This constructs the same exact certificate and never reads a new odd wall height.

## Real-prime replay and scope

In 16,384 independent random address checks, the packed block transform agreed with a direct scalar Lucas sum. To prime 7,999,993, selection reproduces the 597,045 skipped folds reported in the cutoff-variation card. From the startup prime 38,873 through **63,999,979**, the packed version matches the previous lazy certificate at all aggregate targets: **3,780,990 consecutive successors** and maximum stop **161** first at 17,051,981. It executes **74,174,828** integral folds instead of the logical 78,528,645; the other **4,353,817** are replaced by 1,464,162 packed output blocks using 1,717,646 backward-word gathers. The largest single cutoff jump was 152 at 59,300,779; the largest drop was 137. These are counts of operations in different units, not a timing claim. No theorem here ensures the last selected bit exists for every later actual gap.

Archive transfers: [the transfer-matrix subset convolution archive](https://github.com/eliottcassidy2000/math/blob/a10c38083fa0c72d56165cf1a7b9abb613807058/03-artifacts/drafts/transfer-symmetry-web-research.md) supplied the high/low factorization; [Fibonacci fast doubling and Zeckendorf coding](https://github.com/eliottcassidy2000/math/blob/d021f4aa5f1c31caf3bbd40e6ca150ed0203e2dc/04-computation/fib_prime_practical_s116l.py) supplied the idea of summarizing a contiguous operation before expanding individual entries; [the tournament blue-pair study](https://github.com/eliottcassidy2000/math/blob/fa98429e6a0188f9820e04403e888f53d10d397c/04-computation/blue_pairs_deep_n5.py) supplied the distinction between a situated bit flip and a global reversal. These are finite algorithmic transfers, not an absolute shtuka or a Chan–Pak construction.

```js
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
 let a=[1];for(let k=2;k<=start;k++){let b=[p[k]-p[k-1]];for(let v of a)b.push(Math.abs(b.at(-1)-v));a=b;}
 if(a.pop()!==1)throw Error("initial wall");
 let c=a.findLastIndex(x=>x>2)+1;
 let old={D:a.slice(0,c).map(v=>v/2),E:c};
 let sum=0,actual=0,projected=0,fetches=0,max=0,where=0,increases=0,big=0,largestRiseAt=0, largestDrop=0;
 for(let k=start+1;k<p.length;k++){
   let u=(p[k]-p[k-1])/2,t=0,lastHot=u>1?0:-1,A=[u],n=k-2;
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
 return {ends:p.at(-1),n:p.length-1-start,sum,actual,projected,fetches,max,where,increases,big,largestRiseAt,largestDrop};
}
const r=run(64000000); if(r.n!==3780990||r.ends!==63999979||r.actual!==74174828||r.sum!==78528645||r.projected!==1464162||r.fetches!==1717646||r.max!==161||r.where!==17051981||r.big!==152||r.largestRiseAt!==59300779||r.largestDrop!==137)throw Error('packed replay');console.log(r);
```
