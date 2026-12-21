# The repetition-free uniform row155 distance is at most 2,240

Nine [disjoint 76-read blocks](https://github.com/eliottcassidy2000/math/blob/ccfa574db06cd059882285f3e034706d8bb2ab32/research/lagrange-gilbreath-row155-nine-disjoint-uniform-blocks.md) give a uniform distance of 360. Counting available separating reads for the scarcest pair gives an upper bound of 3,000 for a uniform bank. Here **four pair types together lower the unrestricted upper bound to 2,240**, or at most 56 disjoint minimum blocks. This does not restrict nonuniform banks to distance 2,240: using all balanced masks gives minimum distance 3,030 without equal distances.

In fact the fractional relaxation, in which each balanced cut may be used with weight between zero and one but all pair distances must be equal, has exact maximum distance 2,260 and total weight 4,294. The integer bound follows because exact uniform distance is a multiple of 40 by the [four-space restriction](https://github.com/eliottcassidy2000/math/blob/093e4a558ae30041fb5c7ab8b9cc1a9090c1ae0b/research/gilbreath-row155-uniform-period-40-exact-76-physical-reads.md).

## Four-pair upper certificate

Symmetrize a putative uniform bank over permutations of the seven word classes and the simultaneous exchange of the two marked triples and their singleton marks. This preserves the weight bound 0≤w≤1 on each individual cut, and preserves all equal distances. Thus let x_K be the common weight on orbit K. Write N_K for orbit size, a_ij(K) for the number of its cuts separating word labels i,j; all indices below are zero-based. Define
```
V(K) = 2N_K + 15 a_(2,0)(K) − 24 a_(2,1)(K)
             − 12 a_(3,2)(K) + 21 a_(6,2)(K).
```
A direct exact census of the 6,004 balanced masks shows the sum of positive V(K) is 8,588. Since the four displayed coefficients sum to zero, summing x_K V(K) gives twice the total bank weight. It is at most the sum of positive V(K). This prices every nonnegative bank with no repeated cut, without assuming it is built from any particular block or relabeling. Conversely the rational weights in the replay achieve the bound while giving equal weight 2,260 to each pair. No solver assertion is needed for either half.

## Exact replay

```js
const C=[0,1,2,4,8,14,16,32,64,96,128,256,512,1024,1216,2048,4096,8192,16384,16400];
const G=[[2,3,4,5],[7,9],[8],[0],[10,13,14],[6,18,19],[1,11,12,15,16,17]];
const s=[0,1,3,2,5,4,6];
const par=x=>{let p=0;for(;x;x&=x-1)p^=1;return p;};
const key=t=>[t,t.map((a,i)=>G[i].length-a),s.map(i=>t[i]),s.map(i=>G[i].length-t[i])].map(a=>a.join("")).sort()[0];
const pair=[];for(let i=0;i<20;i++)for(let j=0;j<i;j++)pair.push([i,j]);
const P={"2000026":3780,"2000224":5256,"2011114":3800,"2011132":5340,"2101015":6090,"2101033":5886,"2101213":3504,"0101035":6480,"0011332":6480,"0211114":6480,"0101233":6480,"0200224":5040,"0211132":6480,"0101215":6120,"0011134":6480,"0211330":6480}, D=6480;
let n=0,wt=0,per=pair.map(()=>0),V=new Map();
for(let m=0;m<32768;m++){
 const v=C.map(x=>par(x&m));if(v.reduce((a,b)=>a+b,0)!==10)continue;n++;
 const k=key(G.map(g=>g.reduce((a,i)=>a+v[i],0))),u=P[k]||0;
 wt+=u;pair.forEach(([i,j],p)=>per[p]+=u*(v[i]^v[j]));
 const q=2+15*(v[2]^v[0])-24*(v[2]^v[1])-12*(v[3]^v[2])+21*(v[6]^v[2]);
 V.set(k,(V.get(k)||0)+q);
}
if(n!==6004||V.size!==20||[...V.values()].reduce((s,x)=>s+Math.max(0,x),0)!==8588
  ||wt!==4294*D||per.some(x=>x!==2260*D))throw Error("certificate");
```

This is a different obstruction from the nine-copy bottleneck for a fixed relabeling orbit: the bound permits *all* distinct physical XORs. It uses the [finite cut-orbit grammar](https://github.com/eliottcassidy2000/math/blob/8d5533c1e766c16aa4c079b907314ca8111f49f9/research/gilbreath-row155-all-lies-uniform-cut-period.md) rather than count-only capacity, and the [column trade](https://github.com/eliottcassidy2000/math/blob/0a495fee24289f2813c265e3d5759bf8080c257f/research/cauchy-gilbreath-row155-76-distinct-physical-xor-reads.md) still gives no means to attain the new integer ceiling. No statement about new prime bounds or infinite renewal is made.
