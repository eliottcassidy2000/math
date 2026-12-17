# Four local rewrites saturate the depth-64 no-111 join census

At forward depth 64, the positive Collatz shortcut has 74,130 parity classes with no 111 and no prefix slope below 1. These are genuine dyadic classes, robustly nondecreasing relative to the seed through the tested horizon by positive affine carry. [The 100 rule](https://github.com/eliottcassidy2000/math/blob/98e68457db62dc112dd11466d466cac5431da12b/research/fermat-collatz-no-111-100-smaller-join-whole-classes.md) closes 29,348 of them by a fresh smaller branch. The [shared-address compiler](https://github.com/eliottcassidy2000/math/blob/5434484a08de019efdd764c98a0ce23dd64d4908/research/collatz-shared-ternary-cylinder-forward-reverse-census.md), restricted to this corridor, closes exactly **29,411 whole classes** with up to eight inverses at any landing. Three additional local rules account for **all 63** added whole classes, and pass at the least positive lift. The result is finite, not a proof of descent on the remaining classes.

## Local rewriting with the carry

Write z for the height at the start of a marked forward packet; the rival is below the **original seed** only after comparing the following formula on the full affine prefix. Each forward word ends in 0; the alternative incoming path ends in 1, so its last edge is genuinely different. A direct affine calculation gives:

| Forward packet from z | Alternative forward word from the rival | Rival height | Added classes in this order |
|---|---|---|---:|
| 100 | 1 | (z−1)/4 | 29,348 |
| 10000 | 1 | (z−5)/16 | 3 |
| 11001100 | 1101 | (3z−9)/16 | 57 |
| 1001100 | 1101 | (z−5)/8 | 3 |

For the last two rows the shared target y satisfies y≡20 mod 27, so the rival (16y−23)/27 is integral and the four-bit word 1101 is valid. The two identities come from T_(11001100)(z)=(81z+125)/256 and T_(1001100)(z)=(27z+49)/128. The first two use the analogous integrality for an odd immediate predecessor. Positive slope plus validity and strict smaller-source difference at the least positive lift certifies the whole class when the rival's slope in the seed is smaller than 1.

Example: **136,472,591,177,342,971** reaches **213,202,411,983,301,691** at step 58 without previously dropping. The smaller rival **126,342,170,064,178,779** gets there in four steps with word 1101. This is not an intersection of modular multiplication-table cells; both integers reach the exact same height.

## The residue barrier on the remaining 44,719 words

On each of the remaining 44,719 forward words, using all 64 landings does not remove **even one additional eventual ternary subclass** beyond the smaller joins already available at landing zero. To see the exact scope: for x=r+2^64 q, count q modulo 3^8, classifying sufficiently large positive lifts. The root-only surviving residue set, expressed in x rather than q, is the same for every word: **44 residues mod 81**, with 81 the least power-of-three modulus for representing it. Thus each dyadic word leaves 3,564 of the 6,561 marked q residues at the root. The entire forward-and-reverse census leaves 159,378,516 = 44,719·3,564 residues, proving the claimed equality of sets by containment. Arbitrarily long inverse words, unequal horizons, actual first drops beyond 64, and joins that meet by a different method are not excluded.

This is a sharp shared-digit projection in the spirit of the [same-address descent atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/same-address-descent/README.md) and the [35-phase Pell tree](https://github.com/eliottcassidy2000/abstract-structures/blob/c157b34881f2693b152af7e858e5a0d04ff3071e/research/collatz-landing-four-35-phase-tree-and-branch-banks.md): the root mask is restricted on one marked integer, never on separately chosen lifts. Here no Pell hypothesis enters the census.

## Exact replay

Each reverse subtree represents one current arithmetic progression in q. An even inverse retains it. An odd inverse either fails, retains it, or consumes exactly one new base-three digit of q, determined by its residual coefficient. Once a positive smaller rival works on a whole eventual cylinder, deeper inverses cannot improve coverage on that cylinder. A ternary trie forms the union. The stopping bound inside the inverse recursion uses the smallest possible remaining slope (2/3) per inverse; equality is not pruned because of carry. Separately the four-pattern test evaluates strict inequalities on the least positive lift, without relying on the eventual extrapolation of the trie.

```js
const P2=Array.from({length:80},(_,i)=>2n**BigInt(i)),P3=Array.from({length:80},(_,i)=>3n**BigInt(i));
const mod3=x=>Number((x%3n+3n)%3n);
function fwd(H){const out=[];function go(j,r,u,t,run){
 if(j===H){out.push(r);return;}
 for(let e=0;e<2;e++){const s=t+e;if(e&&run===2||P3[s]<P2[j+1])continue;
 const f=Number(u&1n)!==e,a=u+(f?P3[t]:0n);
 go(j+1,r+(f?P2[j]:0n),e?(3n*a+1n)/2n:a/2n,s,e?run+1:0);
 }}go(0,0n,0n,0,0);return out;}
function cover(a,d,b){if(b===true)return true;if(!d)return true;
 b??=[null,null,null];const j=Number(a%3n);
 b[j]=cover(a/3n,d-1,b[j]);return b.every(x=>x===true)?true:b;
}
function mass(a,d){if(!a)return 0n;if(a===true)return P3[d];
 return mass(a[0],d-1)+mass(a[1],d-1)+mass(a[2],d-1);}
function test(H,R){
 const words=fwd(H),M=P2[H],total=P3[R];
 let none=0,some=0,full=0,left=0n,rootLeft=0n,early=[],last=[];
 for(const r of words){let body=null,u=r,B=M,e=-1;
   function visit(k,A,L,t,m,d){
     if(body===true)return;
     const V=M*m;
     if(k&&(L<V||(L===V&&A<r+M*t))){body=cover(t,d,body);return;}
     if(k===R||L*P2[R-k]>V*P3[R-k])return;
     if(k||e!==0)visit(k+1,2n*A,2n*L,t,m,d);
     if(k||e!==1){
       let a=2n*A-1n,l=2n*L,f=mod3(l),g=mod3(a);
       if(!f){if(!g)visit(k+1,a/3n,l/3n,t,m,d);}
       else {const b=BigInt((3-f*g%3)%3);visit(k+1,(a+l*b)/3n,l,t+m*b,3n*m,d+1);}
     }
   }
   for(let i=0;i<=H&&body!==true;i++){
      visit(0,u,B,0n,1n,0);if(i===0)rootLeft+=total-mass(body,R);
      e=Number(u&1n);u=e?(3n*u+1n)/2n:u/2n;B=e?3n*B/2n:B/2n;
   }
   const rem=total-mass(body,R);left+=rem;
   if(!rem)full++;else if(rem===total){none++;if(early.length<6)early.push(r.toString());}else some++;
   if(rem&&last.length<6)last.push([r.toString(),rem.toString()]);
 }
 return {H,R,n:words.length,none,some,full,left:left.toString(),rootLeft:rootLeft.toString(),early,last};
}
function patterns(H){
 const out={base:0,long:0,dbl:0,relay:0,neither:0};
 for(const r of fwd(H)){
  let u=r,B=P2[H],w=0,g=0,a=false,b=false,c=false,d=false;
  for(let i=0;i<=H;i++){
   if(i>=3&&(w&7)===4&&2n*B<3n*P2[H]&&(2n*u-1n)/3n>0n&&(2n*u-1n)/3n<r)a=true;
   if(i>=5&&(w&31)===16&&2n*B<3n*P2[H]&&(2n*u-1n)/3n>0n&&(2n*u-1n)/3n<r)b=true;
   if(i>=8&&w===204&&16n*B<27n*P2[H]&&(16n*u-23n)/27n>0n&&(16n*u-23n)/27n<r)c=true;
   if(i>=7&&(w&127)===76&&16n*B<27n*P2[H]&&(16n*u-23n)/27n>0n&&(16n*u-23n)/27n<r)d=true;
   if(i===H)break;let e=Number(u&1n);w=(w*2+e)&255;u=e?(3n*u+1n)/2n:u/2n;B=e?3n*B/2n:B/2n;
  }
  if(a)out.base++;else if(b)out.long++;else if(c)out.dbl++;else if(d)out.relay++;else out.neither++;
 }
 return out;
}
function rootMask(){
 const keep=Array(3**8).fill(true),words=[];
 function go(k,c,s){if(k===8)return;for(let e=0;e<2;e++){const t=s+e,z=e?3*c+2**k:c;if(3**t>2**(k+1))words.push([2**(k+1),z,3**t]);go(k+1,z,t);}}
 go(0,0,0);
 for(let n=0;n<keep.length;n++)if(words.some(([a,b,m])=>(a*n-b)%m===0))keep[n]=false;
 const period=[1,3,9,27,81,243,729,2187,6561].find(m=>keep.every((v,i)=>v===keep[i%m]));
 return [period,keep.slice(0,period).filter(Boolean).length];
}
const r=test(64,8),s=patterns(64),m=rootMask();
if(r.n!==74130||r.full!==29411||r.some!==44719||r.none!==0||r.left!=="159378516"||
   r.rootLeft!=="264199320"||r.some*3564!==Number(r.left)||
   [s.base,s.long,s.dbl,s.relay,s.neither].join()!=="29348,3,57,3,44719"||m.join()!=="81,44")throw Error("census");
console.log({r,s,m});
```
