# Fermat phase: the exact small-to-large switch and asymmetric early stopping

Use the [original 21+10 raw slots](https://github.com/eliottcassidy2000/math/blob/5f1f16b8c3f3e43eca69ae608d954a940086eb63/research/ramanujan_fermat_phase_twenty_adaptive_reads_20261214.md) for one-error phase recovery. **With the mod-four class supplied beforehand, the optimal small-prime-first, one-switch strategy takes 18 reads.** The bound holds even against first blocks allowed repetitions; the achieving tree repeats no slot. For the unknown-class problem, we give the exact 81-state switch table (no repetitions) and a new prefix-tree capacity bound. No unrestricted depth improvement and no primality claim.

## Why 18 is exact when the class is supplied

At the switch, the small label must be known uniquely: a second live label in the same mod-four class pairs with the same true large label and follows the same second block without using any further lie. If the first block was truthful, the large label still needs eight queries in the worst case, even allowing repeats ([exact class calculation](https://github.com/eliottcassidy2000/math/blob/26839eb051c8015f5ef3eb76d4f0646e285f426f/research/fermat_phase_one_error_forces_large_bank_interleaving_20261214.md)). If the first block spent the lie, the 16 large labels need and admit four truthful queries.

Depth 17 would require every truthful small-prime path to finish by depth 9. Pad truthful first-block paths to depth 9 arbitrarily. At most one truthful label can occur in each sibling pair: if two labels share their first eight replies and split on the ninth, each can imitate the other by that one wrong reply, contradicting uniqueness at the switch. A path that had already switched before their last divergence could not have distinguished them in the first place. There are only 256 sibling pairs for 315 labels. Thus 17 is impossible in this architecture.

For the upper bound, the replay gives a small-prime tree with **truthful branches finished by 10 and all branches by 14** in each of the four supplied classes. At a leaf of the small tree, the label and the exact lie status are both known because its disagreements with the transcript can be counted. Now use the eight-query or four-query large tree as appropriate. Both sums are 18. The recursion verifies both answers under their own deadlines; tests by volume and unread distances only reject states. The four exact upper replays take 68,258, 54,241, 140,241 and 70,103 calls, respectively.

## The exact handoff table without the class supplied

In any possible switch there can be at most one live small label per class. The four entries therefore lie in {absent, clean, spent}. Each live label contributes all 16 large labels in its class and gives them the corresponding live or spent error budget. The exact remaining game is a ten-slot one-error query tree with these initial cost layers.

The minimum interclass Hamming distances of the entire large bank are
```
      0 1 2 3
  0   3 2 1 1
  1   2 3 1 2
  2   1 1 3 1
  3   1 2 1 3
```
The diagonal is over distinct labels of that class. With no rereads, two clean words need distance three, a clean and a spent word need two, and two spent words need one. Thus **at most one clean class can be present**, and an additional spent class is allowed only along the two edges 0–1 and 1–3. Every state that passes this distance screen is solvable by exposing all ten slots. The exact decision tree computation strengthens that observation:

| Minimum remaining reads | Number of switch states |
|---:|---:|
| 0 (empty) | 1 |
| 4 | 4 |
| 5 | 4 |
| 6 | 6 |
| 7 | 1 |
| 8 | 9 |
| Impossible without rereading | 56 |

All nine feasible states containing a clean class take **exactly eight**. In particular a clean class 1 can coexist with both spent classes 0 and 3 without increasing this depth. This exact atlas is a switch criterion, not a strategy for reaching every switch state from the global root within a deadline.

## A prefix capacity gate

For any no-reread small-first strategy with total depth D, all truthful first-block paths must switch by D−8. At a first-block prefix with d replies, write z_i for the surviving clean small labels in residue i. Pad their remaining truthful paths to D−8−d queries. Two clean labels can occupy sibling leaves only if their residues are connected by 0–1 or 1–3: upon copying the final bit one label appears as an additional spent rival at the other label's switch, and all forbidden class pairs make that switch insoluble. Same-class alternatives cannot be finished on the large bank at all. The allowed sibling pairs form a matching with at most min(z_1,z_0+z_3) edges. In particular,
```
z_2 + max(z_1,z_0+z_3) ≤ 2^(D−9−d)
```
whenever at least one clean label remains and d<D−8. At the last permitted depth just use the exact switch test. The general sibling argument needs only the fixed bank distance geometry, not a flat scan of 20,160 phases. At D=19 it consumes at least 1,890 of the 2,048 padded truthful leaf slots at the root, even before tracking spent labels. This does not itself settle depth 19.

## Replay

```js

function sqpow(a,n,p){let z=1%p;for(;n;n=Math.floor(n/2),a=a*a%p)if(n%2)z=z*a%p;return z;}
function board(p,o,n){
 const a=sqpow(2,sqpow(2,n-1,o),p),C=sqpow(2,2*n+3,p);
 return [a,C];
}
function bits(p,o,n,S){
 const [a,C]=board(p,o,n),F=(a*a+1)%p,r=new Uint32Array(Math.ceil(p/32));
 for(let k=0,x=(a+1)%p;k<p;k++,x=(x+C)%p)if(S[(x*x%p-F+p)%p])r[k>>5]|=1<<(k%32);
 return r;
}
function pop(x){x-=x>>>1&0x55555555;x=(x&0x33333333)+(x>>>2&0x33333333);return ((x+(x>>>4)&0x0f0f0f0f)*0x01010101)>>>24;}


const A=[513,724,2491,2255,1921,736,1336,1242,2493,79,911,453,1906,1517,31,2131,1623,2312,2096,2513,961],B=[230600,211838,113579,173483,50230,213198,267043,42555,155399,94949];

function words(p,o,L,Q){
 const sq=new Uint8Array(p);for(let i=0;i<p;i++)sq[i*i%p]=1;
 return Array.from({length:L},(_,i)=>{const[a,C]=board(p,o,i+8),F=(a*a+1)%p;return Q.reduce((z,k,j)=>{const x=(a+1+C*k)%p;return z|(sq[(x*x%p-F+p)%p]<<j);},0);});
}
const w1=words(2521,1260,1260,A),w2=words(274177,128,64,B),W=[];
for(let i=0;i<w1.length;i++)for(let j=i%4;j<w2.length;j+=4)W.push(w1[i]|w2[j]<<A.length);
if(W.length!==20160||new Set(W).size!==W.length)throw Error("CRT");

function asymmetric(words,K,truth,all,max=3000000){
let n=0,seen=new Map,fail=0;function go(Z,O,mask,d){
 if(++n>max)return -2;
 if(Z.length+O.length<=1)return 1;
 const rz=truth-d, ro=all-d;
 if(ro<1 || Z.length&&!rz || Z.length>2**(rz-1)||((ro+1)*Z.length+O.length)>2**ro)return 0;
 const tag=(Z.length+O.length<100)?[d,mask,Z.join(","),O.slice().sort((a,b)=>a-b).join(",")].join(":"):null;if(tag&&seen.has(tag))return seen.get(tag);
 if(Z.length+O.length<=22){const v=[...Z,...O];for(let i=0;i<v.length;i++)for(let j=i+1;j<v.length;j++)if(pop((v[i]^v[j])&mask)<1+(i<Z.length)+(j<Z.length))return 0;}
 const q=[];for(let m=mask;m;m&=m-1){const b=m&-m;let z=0,o=0;for(const w of Z)z+=!!(w&b);for(const w of O)o+=!!(w&b);const x=[Z.length-z,z],y=[O.length-o+z,o+Z.length-z];if(x[0]+y[0]<1||x[1]+y[1]<1)continue;
 if(x.some((v,i)=>v+y[i]>1&&(v>2**(rz-2)||ro*v+y[i]>2**(ro-1))))continue;
 q.push([b,Math.max(...x),Math.max(...y),x[1]>x[0]?1:0]);}
 q.sort((a,b)=>a[1]-b[1]||a[2]-b[2]);for(const [b,,,i] of q){const zs=[[],[]],os=[[],[]];for(const w of Z){const j=w&b?1:0;zs[j].push(w);os[1-j].push(w)}for(const w of O)os[w&b?1:0].push(w);
 const u=go(zs[i],os[i],mask^b,d+1);if(u===-2)return -2;if(!u)continue;const v=go(zs[1-i],os[1-i],mask^b,d+1);if(v===-2)return -2;if(v){if(tag)seen.set(tag,1);return 1;}}
 if(tag)seen.set(tag,0);fail++;return 0;
}
return {ok:go(words,[], (1<<K)-1,0),n,fail};
}
function local(words,all,wanted,cap){
let n=0, hit=0, memo=new Map; function go(Z,O,mask,r){if(++n>cap)return -2; const N=Z.length+O.length;if(N<2)return 1;if(r<=0||(r+1)*Z.length+O.length>2**r)return 0;
const key=r+":"+mask+":"+Z.join(",")+":"+O.slice().sort((a,b)=>a-b).join(",");if(memo.has(key)){hit++;return memo.get(key)}
if(N<=20){const v=[...Z,...O];for(let i=0;i<N;i++)for(let j=i+1;j<N;j++)if(pop((v[i]^v[j])&mask)<1+(i<Z.length)+(j<Z.length))return 0}
const qs=[];for(let m=mask;m;m&=m-1){const b=m&-m;let z=0,x=0;for(const w of Z)z+=+(!!(w&b));for(const w of O)x+=+(!!(w&b));const w1=r*z+Z.length-z+x,w0=r*(Z.length-z)+z+O.length-x;if(Math.max(w1,w0)<=2**(r-1)&&w1&&w0)qs.push([Math.max(w1,w0),b,+(w1>w0)]);}
qs.sort((a,b)=>a[0]-b[0]);for(const [,b,i] of qs){const zs=[[],[]],os=[[],[]];for(const w of Z){const j=+(!!(w&b));zs[j].push(w);os[1-j].push(w)}for(const w of O)os[+(!!(w&b))].push(w);
const a=go(zs[i],os[i],mask^b,r-1);if(a===-2)return -2;if(!a)continue;const f=go(zs[1-i],os[1-i],mask^b,r-1);if(f===-2)return -2;if(f){memo.set(key,1);return 1}
}memo.set(key,0);return 0;}
let [depth,O]=wanted;return [go(words,O,all,depth),n,hit];
}
const T=[];for(let q=0;q<81;q++){let h=q,z=[],o=[],p=[];for(let i=0;i<4;i++){const x=h%3;h=Math.floor(h/3);p.push(x);if(x)w2.forEach((v,j)=>{if(j%4===i)(x===1?z:o).push(v)});}let d=0;for(;d<=10;d++)if(local(z,1023,[d,o],1000000)[0]===1)break;T.push(d);}const stats={};let live=[];
for(let q=0;q<81;q++){let k=q,s=[],Z=[],O=[];for(let i=0;i<4;i++){const v=k%3;k=Math.floor(k/3);s.push(v);if(v)w2.forEach((w,j)=>{if(j%4===i)(v===1?Z:O).push(w)})}const W=[...Z,...O];let bad=false;for(let i=0;i<W.length;i++)for(let j=i+1;j<W.length;j++)if(pop(W[i]^W[j])<1+(i<Z.length)+(j<Z.length))bad=true;
if((T[q]===11)!==bad)throw Error([q,T[q],bad]);stats[T[q]]=(stats[T[q]]??0)+1;if(s.includes(1)&&!bad)live.push([s.join(""),T[q]]);}
const expected={"0":1,"4":4,"5":4,"6":6,"7":1,"8":9,"11":56};if(JSON.stringify(stats)!==JSON.stringify(expected)||live.some(x=>x[1]!==8))throw Error("switch table");
console.log({stats,live});const a=[0,1,2,3].map(i=>asymmetric(w1.filter((_,j)=>j%4===i),21,10,14));
if(a.some((x,i)=>x.ok!==1||x.n!==[68258,54241,140241,70103][i]))throw Error("asymmetric A");
console.log(a);
```
