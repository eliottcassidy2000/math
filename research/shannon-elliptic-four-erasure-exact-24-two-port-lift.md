# Exact four-erasure optimum: 24 lanes for the nine rational CM characters

**Theorem (finite, computer-assisted).** In the multiquadratic lane model for cofinite elliptic trace identification, the unrestricted four-erasure optimum for nine rational CM characters is exactly 24. This proves the finite bank optimum, not BSD or an effective finite-prime rank algorithm.

The [24-lane witness](https://github.com/eliottcassidy2000/math/blob/25b866cb4d79d3077ca0d7ae834eede11db4844d/research/elliptic-four-erasures-24-second-piret-trade.md) has been independently replayed. Its 24 distinct nonzero lanes give minimum ambient distance 7 and every named outside projection has distance 5. For the opposite direction the [prior unrestricted lower bound](https://github.com/eliottcassidy2000/math/blob/07c18b66ddec92c9f70a6585ac7e99b520805eec/research/elliptic-nine-cm-four-erasure-unrestricted-23-bound.md) excludes all n<23 and shows every named row at n=23 has weight six or seven. The new step is a complete census of the common linear lift, rather than branching on named row pairs separately.

## Force a two-port pivot
If every pair of named rows intersected in at most one site, there would be at most 36 pairs of row incidences in the 23 columns. But total incidence is at least 54, so convexity gives at least 39. The outside-distance requirement bounds pair intersection by the smaller row weight minus five. Thus two weight-seven named rows necessarily intersect in exactly two sites. Pin one as R, the other as T. No separate seven-row profile exclusion or low-port bound is needed.

Projection outside R has dimension eight and distance at least five. At length 16 the unique optimal binary [16,8,5] code up to permutation is the shortened QR code; see [Bouyuklieva and Dzhumalieva-Stoeva, Table A6](https://www.mdpi.com/2227-7390/13/15/2491) (one code), [Grassl's construction](https://www.codetables.de/BKLC/BKLC.php?k=8&n=16&q=2) and [the canonical QR frame](https://github.com/eliottcassidy2000/math/blob/dfe05dee00fc7f0fd2ec6d936f4f89288ff82bef/research/elliptic-four-erasure-23-qr-residual-pivot-orbits.md). Label words by selectors u in F2^8 and use the basis 313 times powers of 2 in bit notation. The weight-five words have exactly three eight-element orbits under the eight code-preserving maps j -> 16+t(j+1) mod 17. Representatives are selectors 1,2,8 (masks 313,626,2504).

## Complete lift family, up to harmless symmetries
Any full code with pinned R is
```
 (D[u], (f_1(u),...,f_7(u)) + b (1,...,1)),   u in F2^8, b in F2.
```
Here D is the fixed residual, and the f_i are linear forms represented by eight-bit masks. Choose a lift of T with the first five inside bits zero and last two one. Its selector t has outside weight five. Hence f_1(t)=...=f_5(t)=0 and f_6(t)=f_7(t)=1. Adding any common linear form to all seven f_i leaves the full code unchanged (adjust b), so one of the first five forms can be set to zero. Permute within the five and the two freely; retain the lexicographically least sorted normalized five-tuple among its translates by one of its own entries.

For every selector u other than 0,t, let d be its outside weight off D[t]. The projection off T must have at least five ones for both lifts. On its first five inside sites this requires exactly two or three ones if d=3, and not all equal if d=4. Larger d needs no check. For each pivot t, the QR residual gives twelve pairs u,u+t with d=3 and 26 with d=4. Enumerate sorted first-five forms passing all these tests, including repeated forms; there are exactly 720 with one zero, all with five distinct forms. Translation normalization leaves 144. Each has 128 choices of each of the remaining two forms, considered as an unordered pair with repetition: 8,256 possibilities. Thus exactly 1,188,864 normalized lifts per pivot, 3,566,592 tested in total. Additional equivalent lifts allowed by other automorphisms do not affect the upper bound.

For each complete lift, enumerate every residual selector u with outside weight 5,6,7. Only the smaller-weight inside lift can have total weight six or seven; if it does not, discard. For each v other than 0,u, require
```
 wt(D[v] outside D[u]) + min(k, 7-wt(w)-k) >= 5,
 k = wt(inside(v) outside w),
```
where w is the chosen inside mask of u. This checks both full lifts, and v,v+u give the same minimum. Eligible selectors must span dimension eight to complement R. The census instead finds **at most five eligible selectors** in every lift, including T itself. Counts (excluding R):

| pinned selector | one | two | three | four | five |
|---|---:|---:|---:|---:|---:|
| 1 | 1,062,418 | 116,548 | 9,552 | 336 | 10 |
| 2 | 1,050,430 | 127,507 | 10,529 | 389 | 9 |
| 8 | 1,060,082 | 118,197 | 10,132 | 445 | 8 |

Thus 23 is impossible. The same global lift enforces the residual and the positions of both named ports, rather than allowing independent witnesses for pairs. The [coupled zero/single-port cap](https://github.com/eliottcassidy2000/math/blob/78a451c9a999edb31951dbb46ea0527582838760/research/elliptic-four-erasure-23-qr-zero-port-joint-cap.md) and [Euler's strengthened cap](https://github.com/eliottcassidy2000/math/blob/a618cb5cb56b8fd939738e63940c1171c702d1bc/research/euler-elliptic-four-erasure-23-four-combined-low-ports-excluded.md) were the inspiration; direct completion of the two-port pivot removes the need for those separate exclusions.

## Standalone JavaScript replay

```js
function fiveForms(T) {
const B=[313,626,1252,2504,5008,10016,20032,40064],D=[0];for(const g of B)D.push(...D.map(x=>x^g));const pc=x=>{let n=0;while(x){x&=x-1;n++}return n};let t=T;let A=[],C=[];for(let i=1;i<256;i++)if(i!==t&&i<(i^t)){let w=pc(D[i]&~D[t]);if(w===3)A.push(i);if(w===4)C.push(i)}let F=Array.from({length:256},(_,i)=>i).filter(i=>!(pc(i&t)&1));let M=F.map(f=>A.reduce((m,i,j)=>m|((pc(f&i)&1)<<j),0)),N=F.map(f=>C.reduce((m,i,j)=>m|((pc(f&i)&1)<<j),0));let all=(1<<A.length)-1,all4=(1<<C.length)-1;let h={},examples={},sets=[],total=0;for(let a=0;a<1;a++)for(let b=a;b<128;b++)for(let c=b;c<128;c++){let x=M[a],y=M[b],z=M[c],o=x|y|z,two=(x&y)|(x&z)|(y&z),three=x&y&z;for(let d=c;d<128;d++){let q=M[d],one=o|q,thr=three|(two&q),tw=two|(o&q);if(one!==all||(three&q))continue;let want=all^tw,ban=thr;let p=N[a]|N[b]|N[c]|N[d],r=N[a]&N[b]&N[c]&N[d];for(let e=d;e<128;e++){if((M[e]&want)!==want||(M[e]&ban)||((p|N[e])!==all4)||(r&N[e]))continue;let L=[F[a],F[b],F[c],F[d],F[e]],key=String(new Set(L).size);h[key]=(h[key]||0)+1;examples[key]=L;total++;sets.push(L)}}}return {h,examples,total,sets}
}
function liftCensus(T, sets) {
const B=[313,626,1252,2504,5008,10016,20032,40064],D=[0];for(const g of B)D.push(...D.map(x=>x^g));const pc=new Uint8Array(65536);for(let i=1;i<65536;i++)pc[i]=1+pc[i&(i-1)];const P=Array.from({length:256},(_,f)=>Uint8Array.from({length:256},(_,x)=>pc[f&x]&1));let C=D.flatMap((x,i)=>pc[x]>=5&&pc[x]<=7?[i]:[]);let Z=C.map(t=>D.flatMap((x,i)=>i&&i!==t&&i<(i^t)&&pc[x&~D[t]]<5?[i,5-pc[x&~D[t]]]:[]));let fit=Array.from({length:128},(_,w)=>Uint8Array.from({length:128},(_,u)=>Math.min(pc[u&~w],7-pc[w]-pc[u&~w])));let h={},rankh={},max=0,best;let q=0,valid=0;function rank(S){let p=[],r=0;for(let x of S){while(x&&p[31-Math.clz32(x)])x^=p[31-Math.clz32(x)];if(x){p[31-Math.clz32(x)]=x;r++}}return r}
let F=Array.from({length:256},(_,f)=>f).filter(f=>P[f][T]);for(const L of sets){let V=new Uint8Array(256);for(let j=0;j<5;j++)for(let x=0;x<256;x++)V[x]|=P[L[j]][x]<<j;let baseCand=C.flatMap((t,j)=>{let w=pc[D[t]],v=pc[V[t]];return (v<=7-w||5-v<=7-w)?[j]:[]});for(let i=0;i<F.length;i++)for(let j=i;j<F.length;j++){q++;let p=P[F[i]],r=P[F[j]],S=[];for(let a of baseCand){let t=C[a],w=V[t]|(p[t]<<5)|(r[t]<<6),k=pc[w],d=pc[D[t]];if(k>3){w^=127;k=7-k}if(d+k<6||d+k>7)continue;let z=Z[a],f=fit[w],ok=true;for(let l=0;l<z.length;l+=2){let u=z[l];if(f[V[u]|(p[u]<<5)|(r[u]<<6)]<z[l+1]){ok=false;break}}if(ok)S.push(t)}if(!S.includes(T))throw Error('pin');let n=S.length;h[n]=(h[n]||0)+1;if(n>=8){let d=rank(S);rankh[d]=(rankh[d]||0)+1;if(d===8)valid++;}if(n>max){max=n;best={L,p:F[i],r:F[j],S,rank:rank(S)}}} }return {q,h,rankh,max,best,valid}
}
for (let t of [1,2,8]) {
 const a=fiveForms(t);
 if(a.total!==720||a.h["5"]!==720)throw Error("five forms");
 const sets=a.sets.filter(a=>{let k=a.join(",");return a.every(x=>a.map(y=>x^y).sort((a,b)=>a-b).join(",")>=k)});
 if(sets.length!==144)throw Error("translation normalization");
 const r=liftCensus(t,sets);
 if(r.q!==1188864||r.max!==5||r.valid)throw Error("lift census");
 console.log(t,r);
}
const C=[274,417,262,280,288,448,128,9,18,40,80,37,75,98,196,81,46,5,2,152,160,132,17,332];
const pc=x=>{let n=0;for(;x;x&=x-1)n++;return n};
const W=Array.from({length:512},(_,u)=>C.reduce((s,c,j)=>s|((pc(u&c)%2)<<j),0));
if(new Set(C).size!==24||C.includes(0)||Math.min(...W.slice(1).map(pc))!==7)throw Error("ambient");
for(let i=0;i<9;i++){
 let r=1<<i;
 if(pc(W[r])!==7||Math.min(...W.filter((_,u)=>u&&u!==r).map(w=>pc(w&~W[r])))!==5)throw Error(i);
}
```
