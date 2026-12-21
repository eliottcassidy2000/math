# The strong K4 bank needs only three fixed reports if each carries five low bits

[Littlewood's ten one-bit reports](https://github.com/eliottcassidy2000/math/blob/3130ddd859c2b73b330be73da55eb360cca213d3/research/littlewood-chan-pak-k4-fixed-erasure-ten.md) tolerate one announced erasure in the original 193-mask bank. The [exact-versus-noisy trace card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/exact-vs-noisy-traces/README.md) says to separate number of legal measurements, information per measurement, and kind of fault. Keep the same hosts and enlarge each reported alphabet. Then **three fixed reports, five low bits each**, tolerate one announced erased report. Both this report count and the total of fifteen bits among three-report low-bit panels are sharp in this bank.

## The readout and the exact thresholds

Use Euler's original 193 masks and the same two singleton strongification of the seven-vertex host. The strong Hamilton count is W=H+P, where P is the ordered two-path-cover count. We report the low s bits of (W−1)/2 (equivalently W mod 2^(s+1), with the known low bit removed). The erased report removes all s bits from that host. This is not a model of s separately erasable digits.

For uniform precision four or less no pair separates the 64 cores, even without an erasure. At precision five there are **202** separating unordered pairs and **23** triangles. The masks 3080,3265,3139 form one triangle, i.e. *every* pair of its reports distinguishes all 64 cores. Two reports cannot protect against an erasure even at full precision: the remaining report would need to distinguish all 64 cores, and the maximum number of distinct exact outputs of any single mask is 45.

For unequal precision, form a vertex (mask,s) for each positive width s. Place an edge when the joint transcript is injective; never allow two vertices from the same physical mask. The three-report criterion is precisely a triangle. Search every triangle whose total width is at most 15, so it suffices to try widths 1 through 13 and pairs with combined width from 6 through 14. The exact histogram has **44** triangles at weight 15, and no smaller one. A mixed witness uses (2248,6),(3208,5),(562,4). This does not minimize total bit cost over a different number of measurements, or over arbitrary encoders of a probe count. The earlier 8–10 bracket for one bit *per host* is unchanged.

## Replay

Compute the exact seven-vertex host counts by subset DP and evaluate the two-public-vertex identity. The replay also independently counts all 192 full strong tournaments in the named three-mask panel directly, without using the H+P identity at that step.

```js
console.log((()=>{

const make=function build(n){let N=2*n-1,E=[],B=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);for(let i=n;i<N;i++)for(let j=i+1;j<N;j++)B.push([i,j]);let C=1<<E.length,D=new Uint16Array((1<<N)*N);const masks=[];for(let i=0;i<n;i++)for(let j=0;j<n;j++)if(i!==j){let core=[j,...Array.from({length:n},(_,k)=>k).filter(k=>k!==i&&k!==j)],Q=[];for(let k=0;k<n-1;k++){Q.push(1<<(core[k]*(n-1)+k));if(k+1<core.length)Q.push(1<<(core[k+1]*(n-1)+k));}for(let t=0;t<1<<Q.length;t++){let z=0;Q.forEach((s,k)=>{if(t>>k&1)z|=s;});masks.push(z);}}const A=new Uint16Array(N);let observed=[];for(let q of new Set(masks)){let bank=0n;for(let t=0;t<C;t++){A.fill(0);E.forEach(([i,j],k)=>{if(t>>k&1)A[i]|=1<<j;else A[j]|=1<<i;});for(let [i,j]of B)A[i]|=1<<j;for(let i=0;i<n;i++)for(let j=n;j<N;j++)if(q>>(i*(n-1)+j-n)&1)A[i]|=1<<j;else A[j]|=1<<i;D.fill(0);for(let i=0;i<N;i++)D[(1<<i)*N+i]=1;for(let s=1;s<1<<N;s++)for(let i=0;i<N;i++)if(D[s*N+i])for(let j=0;j<N;j++)if((A[i]>>j&1)&&!(s>>j&1))D[(s|1<<j)*N+j]=(D[(s|1<<j)*N+j]+D[s*N+i])&3;let h=0;for(let i=0;i<N;i++)h+=D[((1<<N)-1)*N+i];if(h&2)bank|=1n<<BigInt(t);}observed.push([q,bank]);}return observed;};

const B=make(4), masks=B.map(([q])=>q);
const edges=[];for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)edges.push([i,j]);
const tab=[];
for(const q of masks){
 const row=new Uint16Array(64);
 for(let w=0;w<64;w++){
  const A=new Uint16Array(7);
  edges.forEach(([i,j],k)=>{if(w>>k&1)A[i]|=1<<j;else A[j]|=1<<i});
  for(let i=4;i<7;i++)for(let j=i+1;j<7;j++)A[i]|=1<<j;
  for(let i=0;i<4;i++)for(let j=4;j<7;j++){if(q>>(3*i+j-4)&1)A[i]|=1<<j;else A[j]|=1<<i}
  const D=new Uint16Array(128*7), F=new Uint16Array(128);F[0]=1;
  for(let i=0;i<7;i++)D[(1<<i)*7+i]=1;
  for(let s=1;s<128;s++)for(let i=0;i<7;i++){const v=D[s*7+i];if(v){F[s]+=v;let x=A[i]&~s;while(x){const a=x&-x;x^=a;D[(s+a)*7+31-Math.clz32(a)]+=v;}}}
  row[w]=F[127]+F.reduce((s,x,i)=>s+x*F[127-i],0);
 }
 tab.push(row);
}

const groups=(t,s)=>{const m=(1<<s)-1, G=new Map();for(let i=0;i<64;i++){let k=((t[i]-1)>>1)&m;if(!G.has(k))G.set(k,[]);G.get(k).push(i);}return [...G.values()];}
let out=[],all=[];
for(let s=1;s<=10;s++){
 const P=tab.map(t=>groups(t,s).flatMap(F=>F.flatMap((a,i)=>F.slice(i+1).map(b=>[a,b])))), m=(1<<s)-1;
 const M=tab.map(()=>new Set());let pairs=0,tries=0, W=[];
 for(let i=0;i<tab.length;i++)for(let j=i+1;j<tab.length;j++)if(P[i].every(([a,b])=>((((tab[j][a]-1)>>1)^((tab[j][b]-1)>>1))&m)!==0)){M[i].add(j);M[j].add(i);pairs++}
 for(let i=0;i<tab.length;i++)for(const j of M[i])if(j>i)for(const k of M[j])if(k>j&&M[k].has(i)){tries++;if(!W.length)W=[masks[i],masks[j],masks[k]];}
 out.push([s,pairs,tries,W]);if(tries)break;
}
let best=40, W=null;

// Precompute exact unequal-width compatibility in a graph whose vertices are (probe, precision).
const N=tab.length, dmin=1,dmax=13, L=[];
for(let i=0;i<N;i++)for(let s=dmin;s<=dmax;s++)L.push([i,s,groups(tab[i],s).flatMap(F=>F.flatMap((a,l)=>F.slice(l+1).map(b=>[a,b])))]);
const A=L.map(()=>new Set());
for(let i=0;i<L.length;i++)for(let j=i+1;j<L.length;j++){
 const [p,s,C]=L[i],[q,t]=L[j],m=(1<<t)-1;
 if(s+t<15&&s+t>=6&&p!==q&&C.every(([a,b])=>((((tab[q][a]-1)>>1)^((tab[q][b]-1)>>1))&m)!==0)){A[i].add(j);A[j].add(i);}
}
let hist={};
for(let i=0;i<L.length;i++)for(let j of A[i])if(j>i)for(let k of A[j])if(k>j&&A[k].has(i)){
 const s=L[i][1]+L[j][1]+L[k][1];if(s>15)continue;hist[s]=(hist[s]??0)+1;
 if(s<best){best=s; W=[i,j,k].map(i=>[masks[L[i][0]],L[i][1]]);}
}
const Q=[3080,3265,3139];let checks=0;
for(const q of Q)for(let w=0;w<64;w++){
 const a=new Uint16Array(9),add=(i,j)=>{a[i]|=1<<j};
 edges.forEach(([i,j],k)=>w>>k&1?add(i,j):add(j,i));
 for(let i=4;i<7;i++)for(let j=i+1;j<7;j++)add(i,j);
 for(let i=0;i<4;i++)for(let j=4;j<7;j++)q>>(3*i+j-4)&1?add(i,j):add(j,i);
 for(let i=0;i<7;i++){add(7,i);add(i,8)}add(8,7);
 const D=new Uint32Array(512*9);for(let i=0;i<9;i++)D[(1<<i)*9+i]=1;
 for(let s=1;s<512;s++)for(let i=0;i<9;i++)if(D[s*9+i]){
  let x=a[i]&~s;while(x){const t=x&-x;x^=t;D[(s+t)*9+31-Math.clz32(t)]+=D[s*9+i];}
 }
 if(D.slice(511*9).reduce((s,x)=>s+x,0)!==tab[masks.indexOf(q)][w])throw Error("strong");checks++;
}
return [out,best,W,hist,Math.max(...tab.flatMap(v=>[...v])),checks];

})());
```
